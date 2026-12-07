"""Beta QC, local probe annotation and signed regional methylation tests."""

import re
from itertools import groupby

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from ultimate.nonrna_statistics import fdr, local_ora, write_table
from ultimate.plot_style import apply_clinical_journal_style, save_figure


DMR_WARNING = "相邻探针空间自相关可能使名义 P 值偏小，请结合平均 beta 差值和方向一致比例解读。"
ORA_WARNING = "基因探针覆盖密度和基因长度会影响富集结果，建议用 gometh 等探针密度校正方法复核。"
ANNOTATION_HANDOFF = "annotation_handoff_required_for_genomic_context"
ANNOTATION_FIELDS = ("chr", "pos", "gene", "relation_to_island", "feature_group")


def m_values(beta):
    clipped = beta.clip(1e-4, 1 - 1e-4)
    return np.log2(clipped / (1 - clipped))


def prepare_beta(raw, samples, condition, options, tables, figures):
    invalid = raw.lt(0) | raw.gt(1)
    beta = raw.mask(invalid)
    policy = options.get("out_of_range_policy", "error")
    if policy not in {"error", "filter"}:
        raise ValueError("methylation.out_of_range_policy must be error or filter")
    n_observed = int(raw.notna().sum().sum())
    fraction = invalid.to_numpy().sum() / max(n_observed, 1)
    severe = fraction > 0.05 or raw.gt(1.05).any().any() or raw.lt(-0.05).any().any()
    blocked = severe or (policy == "error" and invalid.any().any())
    sample_max = float(options.get("max_sample_missing", 0.5))
    probe_max = float(options.get("max_probe_missing", 0.5))
    if not (0 <= sample_max <= 1 and 0 <= probe_max <= 1):
        raise ValueError("methylation missingness thresholds must be between 0 and 1")
    keep_samples = beta.isna().mean().le(sample_max)
    qc = pd.DataFrame({
        "sample_id": raw.columns, "median_beta": beta.median().to_numpy(), "mean_beta": beta.mean().to_numpy(),
        "missing_fraction": raw.isna().mean().to_numpy(),
        "missing_after_range_filter": beta.isna().mean().to_numpy(),
        "out_of_range_n": invalid.sum().to_numpy(), "out_of_range_fraction": invalid.mean().to_numpy(),
        "hypomethylated_fraction": (beta.lt(0.2).sum() / beta.count()).to_numpy(),
        "hypermethylated_fraction": (beta.gt(0.8).sum() / beta.count()).to_numpy(),
        "sample_status": np.where(blocked, "blocked", np.where(keep_samples, "retained", "excluded")),
        "out_of_range_policy": policy,
    })
    paths = {"methylation_qc": write_table(qc, tables, "methylation_qc")}
    if blocked:
        return beta, paths, {}, "invalid_beta_range"
    beta = beta.loc[:, keep_samples]
    probe_missing = beta.isna().mean(axis=1)
    excluded = probe_missing.isna() | probe_missing.gt(probe_max)
    paths["methylation_excluded_probes"] = write_table(pd.DataFrame({
        "probe_id": beta.index[excluded], "missing_fraction": probe_missing[excluded],
        "reason": "max_probe_missing_exceeded_or_no_retained_samples",
    }), tables, "methylation_excluded_probes")
    beta = beta.loc[~excluded]
    transformed = m_values(beta)
    paths["m_value_matrix"] = write_table(transformed, tables, "m_value_matrix", index=True)
    paths["methylation_mvalue_summary"] = write_table(pd.DataFrame({
        "sample_id": beta.columns, "mean_beta": beta.mean().to_numpy(),
        "median_beta": beta.median().to_numpy(), "mean_m_value": transformed.mean().to_numpy(),
        "median_m_value": transformed.median().to_numpy(),
    }), tables, "methylation_mvalue_summary")
    figure = figures / "beta_density.png"
    style = apply_clinical_journal_style()
    _, ax = plt.subplots(figsize=(6, 4), layout="constrained")
    groups = samples.set_index("sample_id")[condition].astype(str) if condition in samples and "sample_id" in samples else pd.Series(dtype=str)
    groups.index = groups.index.astype(str)
    groups = groups[~groups.index.duplicated()].reindex(beta.columns).fillna("unlabelled")
    for group, group_columns in groups.groupby(groups):
        values = beta[group_columns.index].to_numpy().ravel()
        values = values[np.isfinite(values)]
        if len(values) > 1 and np.ptp(values) > 0:
            sns.kdeplot(values, ax=ax, label=group, clip=(0, 1))
        elif len(values):
            ax.axvline(values[0], label=group)
    if ax.lines:
        ax.legend()
    ax.set(xlim=(0, 1), xlabel="Beta value", ylabel="Density", title="Observed methylation beta by group")
    save_figure(figure, style=style)
    return beta, paths, {"beta_density": str(figure)}, ""


def read_annotation(path):
    if not path:
        return None, "missing_probe_annotation"
    try:
        annotation = pd.read_csv(path, sep="\t", dtype=str)
    except (OSError, ValueError):
        return None, "unreadable_probe_annotation"
    if not {"probe_id", "chr", "pos"}.issubset(annotation):
        return None, "invalid_probe_annotation_columns"
    position = pd.to_numeric(annotation["pos"], errors="coerce")
    valid = (position.ge(1) & position.le(np.iinfo(np.int32).max) & position.mod(1).eq(0)
             & annotation["chr"].str.fullmatch(r"[A-Za-z0-9_.-]+", na=False)
             & annotation["probe_id"].str.strip().str.len().gt(0))
    annotation = annotation.loc[valid].copy()
    annotation = annotation.loc[~annotation["probe_id"].duplicated(keep=False)]
    if annotation.empty:
        return None, "no_valid_probe_annotation"
    annotation["pos"] = position.loc[annotation.index].astype(int)
    annotation["chr"] = annotation["chr"].str.replace(r"^chr", "", case=False, regex=True).str.upper()
    annotation = annotation.loc[annotation["chr"].str.len().gt(0)]
    fields = [key for key in ANNOTATION_FIELDS if key in annotation]
    return annotation[["probe_id", *fields]], ""


def _chromosome_order(chromosome):
    return int(chromosome) if chromosome.isdecimal() else {"X": 1000, "Y": 1001, "M": 1002, "MT": 1002}.get(chromosome, 1003)


def _genes(values):
    return {gene.strip() for value in values.dropna() for gene in re.split(r"[,;|]", value) if gene.strip()}


def dmrs(frame, max_gap=1000, min_probes=3):
    if max_gap < 0 or min_probes < 2:
        raise ValueError("methylation DMR requires a nonnegative gap and at least two probes")
    valid = frame.dropna(subset=["chr", "pos", "P.Value", "m_value_delta", "beta_delta"]).sort_values(["chr", "pos", "probe_id"])
    regions = []
    for chrom, probes in valid.groupby("chr", sort=False):
        for _, group in groupby(zip(probes["pos"].diff().gt(max_gap).cumsum(), probes.index), key=lambda x: x[0]):
            block = probes.loc[[idx for _, idx in group]]
            if len(block) < min_probes:
                continue
            signs = np.sign(block["m_value_delta"].to_numpy())
            z = stats.norm.isf(block["P.Value"].clip(2 * np.finfo(float).tiny, 1).to_numpy() / 2)
            combined = (signs * z).sum() / np.sqrt(len(block))
            start, end = int(block["pos"].iloc[0]), int(block["pos"].iloc[-1])
            regions.append({
                "region_id": f"chr{chrom}:{start}-{end}", "chr": chrom, "start": start, "end": end,
                "width_bp": end - start + 1, "n_probes": len(block), "stouffer_z": combined,
                "consistent_direction_fraction": float(np.mean(signs == np.sign(combined))) if combined else 0,
                "mean_beta_delta": block["beta_delta"].mean(), "mean_m_value_delta": block["m_value_delta"].mean(),
                "pvalue": 2 * stats.norm.sf(abs(combined)), "probes": ",".join(block["probe_id"]),
                "genes": ",".join(sorted(_genes(block.get("gene", pd.Series(dtype=str))))),
                "method": "signed_Stouffer_BH", "warning": DMR_WARNING, "status": "ready",
            })
    if not regions:
        return pd.DataFrame([{"status": "skipped", "reason": "no_candidate_regions", "warning": DMR_WARNING}])
    result = pd.DataFrame(regions)
    result["padj"] = fdr(result["pvalue"])
    return result.sort_values(["padj", "pvalue", "region_id"])


def region_summary(frame):
    rows = []
    for field in ("relation_to_island", "feature_group"):
        if field not in frame:
            continue
        annotated = frame.dropna(subset=[field, "padj", "m_value_delta"])
        for label in sorted(annotated[field].unique()):
            member = annotated[field].eq(label)
            for direction, multiplier in (("hyper", 1), ("hypo", -1)):
                hit = annotated["padj"].lt(0.05) & (multiplier * annotated["m_value_delta"]).gt(0)
                table = [[int((member & hit).sum()), int((member & ~hit).sum())],
                         [int((~member & hit).sum()), int((~member & ~hit).sum())]]
                test = stats.fisher_exact(table, alternative="greater")
                rows.append((field, label, direction, table[0][0], int(member.sum()), test.statistic, test.pvalue))
    result = pd.DataFrame(rows, columns=["annotation_field", "category", "direction", "n_dmp", "n_tested",
                                        "odds_ratio", "pvalue"])
    result["padj"] = fdr(result["pvalue"])
    return result


def methylation_context(result, options, config, tables, figures):
    annotation, reason = read_annotation(options.get("probe_annotation"))
    result["probe_id"] = result["region_id"].astype(str)
    result["annotation_status"] = ANNOTATION_HANDOFF
    paths, images = {}, {}
    if annotation is not None:
        result = result.merge(annotation, on="probe_id", how="left", validate="one_to_one")
        result.loc[result["pos"].notna(), "annotation_status"] = "annotated_local_manifest"
        if not result["pos"].notna().any():
            reason = "no_matching_probe_annotation"
    if reason:
        paths["methylation_dmr_results"] = write_table(
            pd.DataFrame([{"status": "skipped", "reason": reason}]), tables, "methylation_dmr_results")
        return result, paths, images

    annotated = result.loc[result["pos"].notna()].copy()
    regions = dmrs(annotated, int(options.get("dmr_max_gap_bp", 1000)), int(options.get("min_probes_per_dmr", 3)))
    summary = region_summary(annotated)
    paths["methylation_dmr_results"] = write_table(regions, tables, "methylation_dmr_results")
    paths["methylation_region_summary"] = write_table(summary, tables, "methylation_region_summary")
    images.update(_context_plots(annotated, regions, summary, figures))
    significant = annotated.loc[annotated["padj"].lt(0.05)]
    dmp_genes = _genes(significant.get("gene", pd.Series(dtype=str)))
    dmr_genes = _genes(regions.loc[regions["padj"].lt(0.05), "genes"]) if "padj" in regions else set()
    background = _genes(annotated.get("gene", pd.Series(dtype=str)))
    ora = local_ora(config, "methylation", {"DMP": dmp_genes, "DMR": dmr_genes}, background)
    ora["warning"] = ORA_WARNING
    paths["methylation_gene_set_enrichment"] = write_table(ora, tables, "methylation_gene_set_enrichment")
    return result, paths, images


def _context_plots(frame, regions, summary, figures):
    style = apply_clinical_journal_style()
    _, ax = plt.subplots(figsize=(10, 4), layout="constrained")
    offset, ticks, labels = 0, [], []
    for i, chr_id in enumerate(sorted(frame["chr"].unique(), key=lambda c: (_chromosome_order(c), c))):
        probes = frame.loc[frame["chr"].eq(chr_id)]
        start, end = probes["pos"].min(), probes["pos"].max()
        x = probes["pos"] - start + offset
        ax.scatter(x, -np.log10(probes["P.Value"].clip(lower=1e-300)), s=9,
                   c=style["primary"] if i % 2 == 0 else style["muted"])
        if "padj" in regions:
            hits = regions.loc[regions["chr"].eq(chr_id) & regions["padj"].lt(0.05)]
            for hit in hits.itertuples():
                ax.axvspan(offset + hit.start - start, offset + hit.end - start, alpha=0.25, color=style["case"])
        ticks.append((x.min() + x.max()) / 2)
        labels.append(chr_id)
        offset += end - start + max(1, (end - start) * 0.02)
    ax.set(xticks=ticks, xticklabels=labels, xlabel="Chromosome", ylabel="−log₁₀(P)", title="Probe-level tests and FDR-significant DMRs")
    manhattan = figures / "methylation_manhattan.png"
    save_figure(manhattan, style=style)

    _, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax, field, title in zip(axes, ("relation_to_island", "feature_group"), ("CpG island context", "Genomic feature")):
        subset = summary.loc[summary["annotation_field"].eq(field)]
        if not subset.empty:
            counts = subset.pivot(index="category", columns="direction", values="n_dmp")
            counts[["hyper", "hypo"]].plot.barh(stacked=True, ax=ax, color=[style["case"], style["control"]])
        else:
            ax.text(0.5, 0.5, "Annotation unavailable", transform=ax.transAxes, ha="center")
        ax.set(title=title, xlabel="DMPs (FDR < 0.05)", ylabel="")
    region_plot = figures / "methylation_region_summary.png"
    save_figure(region_plot, style=style)
    return {"methylation_manhattan": str(manhattan), "methylation_region_summary": str(region_plot)}
