"""Missingness-aware protein abundance QC, normalization and co-abundance."""

from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ultimate.nonrna_statistics import correlation, fdr, local_ora, write_table
from ultimate.enrichment_backend import _plot_dotplot
from ultimate.plot_style import apply_clinical_journal_style, save_figure


PPI_WARNING = "共丰度相关不等于物理蛋白互作（PPI）。Correlation is not evidence of physical interaction."


def prepare_abundance(matrix, options):
    matrix = matrix.replace([np.inf, -np.inf], np.nan)
    scale = options.get("input_scale", "auto")
    if scale == "auto":
        scale = "intensity" if matrix.min().min() >= 0 and matrix.max().max() > 50 else "log2"
    if scale not in {"intensity", "log2"}:
        raise ValueError("proteomics.input_scale must be auto, intensity or log2")
    zero_missing = options.get("zero_as_missing", scale == "intensity")
    raw = matrix.mask(matrix == 0) if zero_missing else matrix
    if scale == "intensity":
        raw = raw.mask(raw < 0)
        if not zero_missing and raw.eq(0).any().any():
            # A zero can be an observation on the explicitly selected count scale.
            logged = np.log2(raw + 1)
            transform = "log2(x+1)"
        else:
            logged = np.log2(raw)
            transform = "log2(x)"
    else:
        logged = raw.copy()
        transform = "none (log2 input)"
    mode = options.get("normalization", "median_center")
    if mode == "median_center":
        medians = logged.median(axis=0)
        normalized = logged - medians + medians.median()
    elif mode == "quantile":
        normalized = quantile_normalize(logged)
    elif mode == "none":
        normalized = logged.copy()
    else:
        raise ValueError("proteomics.normalization must be median_center, quantile or none")
    return raw, logged, normalized, {
        "input_scale": scale, "input_transform": transform, "zero_as_missing": zero_missing, "normalization": mode,
        "negative_intensity_cells_excluded": int(matrix.lt(0).sum().sum()) if scale == "intensity" else 0,
    }


def quantile_normalize(matrix):
    """Match observed distributions on a shared quantile grid and preserve NA positions."""
    observed = [series.dropna().to_numpy() for _, series in matrix.items()]
    largest = max(map(len, observed), default=0)
    if largest == 0:
        return matrix.copy()
    grid = (np.arange(largest) + 0.5) / largest
    target = np.mean([np.quantile(values, grid, method="inverted_cdf") for values in observed if len(values)], axis=0)
    result = matrix.copy()
    for col, values in zip(matrix.columns, observed):
        if len(values):
            ranks = (np.arange(len(values)) + 0.5) / len(values)
            reference = pd.Series(np.interp(ranks, grid, target), index=np.sort(values)).groupby(level=0).mean()
            result.loc[matrix[col].notna(), col] = reference.reindex(values).to_numpy()
    return result


def write_abundance_qc(raw, logged, normalized, group, method, tables, figures):
    qc = pd.DataFrame({
        "sample_id": raw.columns, "median_abundance": raw.median().to_numpy(),
        "missing_fraction": raw.isna().mean().to_numpy(), "detected_proteins": raw.count().to_numpy(),
        "median_log2_before_normalization": logged.median().to_numpy(),
        "median_log2_after_normalization": normalized.median().to_numpy(),
    })
    missing = pd.DataFrame({
        "feature_id": raw.index, "missing_fraction": raw.isna().mean(axis=1),
        "detected_samples": raw.count(axis=1), "mean_abundance": raw.mean(axis=1),
        "mean_log2_abundance": logged.mean(axis=1),
    })
    for label in ("control", "case"):
        values = raw[group[f"{label}_cols"]]
        missing[f"n_valid_{label}"] = values.count(axis=1)
        missing[f"mean_abundance_{label}"] = values.mean(axis=1)
    rho, pvalue, n = correlation(missing["mean_log2_abundance"], missing["missing_fraction"], "spearman")
    interpretation = "lower abundance is associated with missingness, consistent with left-censoring"
    if not np.isfinite(rho):
        interpretation = "diagnostic not estimable with constant values or too few observed proteins"
    elif rho >= 0 or pvalue >= 0.05:
        interpretation = "no significant inverse association detected"
    diagnostic = pd.DataFrame([dict(
        spearman_rho=rho, pvalue=pvalue, n_proteins=n, overall_missing_fraction=raw.isna().to_numpy().mean(),
        interpretation=interpretation, limitation="An abundance association alone cannot identify MNAR or establish MAR.",
        **method,
    )])
    result = {
        "normalized_abundance": write_table(normalized, tables, "normalized_abundance", index=True),
        "abundance_qc": write_table(qc, tables, "abundance_qc"),
        "missingness_summary": write_table(missing, tables, "missingness_summary"),
        "proteomics_missingness_diagnostic": write_table(diagnostic, tables, "proteomics_missingness_diagnostic"),
    }
    style = apply_clinical_journal_style()
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    axes[0].bar(np.arange(len(qc)), qc["missing_fraction"], color=style["primary"])
    axes[0].set(xlabel="Sample (matrix order)", ylabel="Missing fraction", ylim=(0, 1))
    axes[1].scatter(missing["mean_log2_abundance"], missing["missing_fraction"], s=10, alpha=0.6)
    axes[1].set(xlabel="Mean detected log2 abundance", ylabel="Missing fraction", title=f"Spearman ρ = {rho:.2f}")
    diagnostic_png = figures / "proteomics_missingness_qc.png"
    save_figure(diagnostic_png, style=style)

    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, layout="constrained")
    for ax, frame, title in zip(axes, (logged, normalized), ("Before normalization", method["normalization"])):
        ax.boxplot([sample.dropna() for _, sample in frame.items()], showfliers=False)
        ax.set(title=title, ylabel="Log2 abundance")
    axes[-1].set_xlabel("Sample (matrix order)")
    normalization_png = figures / "proteomics_normalization_qc.png"
    save_figure(normalization_png, style=style)
    return result, {"proteomics_missingness_qc": str(diagnostic_png), "proteomics_normalization_qc": str(normalization_png)}


def finish_sensitivity(path):
    frame = pd.read_csv(path, sep="\t")
    observed = frame["padj_observed"].lt(0.05)
    imputed = frame["padj_imputed"].lt(0.05)
    r, _, n = correlation(frame["logFC_observed"], frame["logFC_imputed"])
    frame["logFC_pearson_r"] = r
    frame["n_effects_compared"] = n
    frame["significant_overlap_n"] = int((observed & imputed).sum())
    frame["significant_overlap_jaccard"] = (observed & imputed).sum() / (observed | imputed).sum() if (observed | imputed).any() else np.nan
    frame["imputation_dependent_hit"] = imputed & ~observed & frame["imputed_fraction"].ge(0.2)
    frame.to_csv(path, sep="\t", index=False)


def write_protein_results(matrix, stats, options, tables):
    stats = stats.sort_values("padj", na_position="last")
    stats = stats.assign(backend_note=stats.get("method", stats.get("test_method", "not_recorded")))
    outputs = {"differential_proteins": write_table(stats, tables, "differential_proteins")}
    outputs["enrichment_handoff"] = write_table(
        stats[["feature_id", "log2FC", "padj"]].assign(handoff_type="local gene-set enrichment input"),
        tables, "enrichment_handoff",
    )
    method = options.get("coabundance_method", "spearman")
    if method not in {"spearman", "pearson"}:
        raise ValueError("proteomics.coabundance_method must be spearman or pearson")
    top_de = stats.loc[stats["padj"].lt(0.05), "feature_id"].head(20)
    top_var = matrix.var(axis=1).dropna().nlargest(40).index
    features = list(dict.fromkeys([*top_de, *top_var]))[:40]
    rows = []
    for left, right in combinations(features, 2):
        r, pvalue, n = correlation(matrix.loc[left], matrix.loc[right], method, min_samples=4)
        rows.append((left, right, r, pvalue, n, method))
    edges = pd.DataFrame(rows, columns=["protein_a", "protein_b", "r", "pvalue", "n_samples", "method"])
    edges["padj"] = fdr(edges["pvalue"])
    edges["warning"] = PPI_WARNING
    outputs["proteomics_coabundance"] = write_table(edges.sort_values("padj"), tables, "proteomics_coabundance")
    ppi = edges.loc[edges["padj"].lt(0.05)].assign(edge_type="coabundance_correlation", score=lambda x: x["r"])
    outputs["ppi_export"] = write_table(ppi, tables, "ppi_export")
    return outputs


def write_ma_plot(result, figures):
    style = apply_clinical_journal_style()
    _, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    ax.scatter(result["AveExpr"], result["logFC"], c=np.where(result["padj"].lt(0.05), style["case"], style["neutral"]),
               s=12, alpha=0.7)
    ax.axhline(0, color=style["muted"], lw=0.8)
    ax.set(xlabel="Average log2 abundance", ylabel="Adjusted log2 fold change", title="Proteomics MA plot")
    path = figures / "proteomics_ma_plot.png"
    save_figure(path, style=style)
    return str(path)


def proteomics_ora(result, config, tables, figures, analysis_level):
    tested = result.dropna(subset=["feature_id", "padj", "log2FC"])
    significant = tested.loc[tested["padj"].lt(0.05)]
    selections = {label: significant.loc[significant["log2FC"] * sign > 0, "feature_id"]
                  for label, sign in (("up", 1), ("down", -1))}
    ora = local_ora(config, "proteomics", selections, set(tested["feature_id"]))
    if not ora["status"].eq("ready").any():
        return None
    status_path = write_table(pd.DataFrame([{
        "backend_id": "enrichment.gsea_ora_local", "status": "ready", "engine": "python_hypergeometric_ORA",
        "analysis_level": analysis_level, "network_access": "none_local_gmt_only",
    }]), tables, "enrichment_backend_status")
    ora["fold_enrichment"] = ora["overlap_size"] / (ora["selection_size"] * ora["gene_set_size"] / ora["background_size"])
    table_path = write_table(ora, tables, "enrichment_results")
    plot_path = figures / "enrichment_dotplot.png"
    _plot_dotplot(ora.assign(Term=ora["selection"] + " · " + ora["term"], **{"FDR q-val": ora["padj"]}), plot_path)
    return {"status": "ready", "reason": "", "engine": "python_hypergeometric_ORA",
            "artifacts": {"enrichment_results": table_path, "enrichment_backend_status": status_path,
                          "enrichment_dotplot": str(plot_path)}}
