"""Trait coding and downstream statistics for WGCNA module eigengenes."""

import json
import re
import subprocess

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from ultimate.env_router import resolve_packaged_asset, resolve_rscript
from ultimate.nonrna_statistics import correlation, fdr, local_ora, write_table
from ultimate.plot_style import apply_clinical_journal_style, continuous_cmap, save_figure


INTERPRETATION = "软阈值诊断描述网络拓扑拟合。模块与性状的相关性不代表因果关系。"
IDENTIFIER = re.compile(r"(^id$|_id$|^id_|barcode|^sample$|^subject$|^patient$)", re.I)


def encode_traits(samples, design, options):
    condition = str(design.get("condition_column", "condition"))
    requested = options.get("trait_columns")
    candidates = [column for column in samples if not IDENTIFIER.search(column)] if requested is None else requested
    if isinstance(candidates, str):
        candidates = [candidates]
    if not isinstance(candidates, (list, tuple)):
        raise ValueError("wgcna.trait_columns must be a list of sample column names")
    candidates = list(dict.fromkeys(candidates))
    condition_levels = [str(design.get("control", "control")), str(design.get("case", "treated"))]
    ordinal = options.get("trait_levels") or {}
    encoded = pd.DataFrame(index=samples.index)
    rows = []
    for column in candidates:
        mode = reason = reference = positive = ""
        if column not in samples or IDENTIFIER.search(column):
            reason = "missing_or_identifier_column"
        else:
            values = samples[column].replace(r"^\s*$", np.nan, regex=True)
            labels = values.dropna().astype(str)
            if column in ordinal:
                levels = [str(x) for x in ordinal[column]]
                if len(levels) < 2 or len(levels) != len(set(levels)) or not set(labels).issubset(levels):
                    reason = "invalid_ordinal_levels"
                else:
                    code = values.astype("string").map({label: i for i, label in enumerate(levels)})
                    mode, reference, positive = "ordinal", levels[0], levels[-1]
            elif column == condition and set(labels).issubset(condition_levels):
                levels = condition_levels
                reference, positive = levels
                mode, code = "binary", values.astype("string").map({reference: 0, positive: 1})
            elif labels.nunique() == 2:
                reference, positive = sorted(labels.unique())
                mode, code = "binary", values.astype("string").map({reference: 0, positive: 1})
            else:
                code = pd.to_numeric(values, errors="coerce").replace([np.inf, -np.inf], np.nan)
                if code.notna().sum() != len(labels):
                    reason = "unordered_multilevel_or_nonnumeric"
                else:
                    mode = "numeric"
            if not reason:
                if code.nunique() < 2:
                    reason = "constant_or_missing"
                else:
                    encoded[column] = code.astype(float)
        rows.append((column, mode, reference, positive, "skipped" if reason else "ready", reason))
    audit = pd.DataFrame(rows, columns=["trait", "encoding", "reference", "positive", "status", "reason"])
    primary = options.get("primary_trait", condition)
    if primary not in encoded:
        primary = next(iter(encoded), "")
    audit["primary"] = audit["trait"].eq(primary)
    return encoded, primary, audit


def module_statistics(matrix, assignments, eigengenes, traits, primary, hub_limit):
    matrix = matrix.reindex(index=assignments["feature_id"], columns=eigengenes.index)
    traits = traits.reindex(eigengenes.index)
    members = []
    for feature, module in assignments[["feature_id", "module"]].itertuples(index=False, name=None):
        values = matrix.loc[feature]
        membership = correlation(values, eigengenes[module]) if module in eigengenes else (np.nan, np.nan, 0)
        gs = correlation(values, traits[primary]) if primary else (np.nan, np.nan, 0)
        members.append((membership[0], membership[1], gs[0], gs[1], primary))
    assignments[["kME", "kME_pvalue", "GS", "GS_pvalue", "GS_trait"]] = pd.DataFrame(members, index=assignments.index)
    eligible = assignments.loc[assignments["module"].ne("grey") & assignments["kME"].notna()].copy()
    eligible["abs_kME"] = eligible["kME"].abs()
    hubs = eligible.sort_values(["module", "abs_kME", "feature_id"], ascending=[True, False, True]).groupby("module").head(hub_limit).copy()
    hubs["rank"] = hubs.groupby("module").cumcount() + 1
    counts = assignments.groupby("module").size()
    top = hubs.loc[hubs["rank"].eq(1)].set_index("module")["feature_id"]
    rows = []
    for module in eigengenes:
        for trait in traits:
            r, pvalue, n = correlation(eigengenes[module], traits[trait])
            rows.append((module, trait, r, pvalue, n, counts[module], top.get(module, "")))
    associations = pd.DataFrame(rows, columns=["module", "trait", "r", "pvalue", "n_samples", "n_features", "top_hub_gene"])
    associations["padj"] = fdr(associations["pvalue"])
    associations["trait_correlation"] = associations["r"]
    associations["trait_pvalue"] = associations["pvalue"]
    associations["hub_gene"] = associations["top_hub_gene"]
    associations["warning"] = INTERPRETATION
    return assignments, associations, hubs


def _plots(diag, associations, figures):
    style = apply_clinical_journal_style()
    selected = diag.loc[diag["selected"], "power"].iloc[0]
    _, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    signed_r2 = -np.sign(diag["slope"]) * diag["scale_free_r2"]
    for ax, values, label in zip(axes, (signed_r2, diag["mean_connectivity"]),
                                 ("Signed scale-free fit R²", "Mean connectivity")):
        ax.plot(diag["power"], values, ".-", color=style["primary"])
        ax.axvline(selected, ls="--", color=style["case"], label=f"Power {selected}")
        ax.set(xlabel="Power", ylabel=label)
        ax.legend()
    axes[0].axhline(0.85, ls=":", color=style["muted"])
    path = figures / "wgcna_soft_threshold.png"
    save_figure(path, style=style)
    outputs = {"wgcna_soft_threshold": str(path)}
    if not associations.empty:
        matrix = associations.pivot(index="module", columns="trait", values="r")
        padj = associations.pivot(index="module", columns="trait", values="padj")
        annotations = matrix.map(lambda value: f"{value:.2f}" if np.isfinite(value) else "")
        annotations += padj.map(lambda p: "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "")
        _, ax = plt.subplots(figsize=(max(5, len(matrix.columns)), max(3, len(matrix) * .5)), layout="constrained")
        sns.heatmap(matrix, ax=ax, annot=annotations, fmt="", vmin=-1, vmax=1, center=0,
                    cmap=continuous_cmap(style), cbar_kws={"label": "Pearson r"})
        ax.set(title="Module–trait associations (BH FDR)", xlabel="", ylabel="Module")
        path = figures / "wgcna_module_trait_heatmap.png"
        save_figure(path, style=style)
        outputs["wgcna_module_trait_heatmap"] = str(path)
    return outputs


def run_wgcna(matrix, metadata, tables, figures, objects, config, options, design, *, analysis_level="validated_backend"):
    figures.mkdir(parents=True, exist_ok=True)
    objects.mkdir(parents=True, exist_ok=True)
    module_path = tables / "wgcna_module_assignments.tsv"
    trait_path = tables / "wgcna_trait_associations.tsv"
    paths = {"wgcna_module_assignments": str(module_path), "wgcna_trait_associations": str(trait_path)}
    n_samples = matrix.shape[1]

    def skip(reason):
        status = pd.DataFrame([dict(status="skipped", skip_reason=reason, module="none", n_samples=n_samples)])
        for path in (module_path, trait_path):
            status.to_csv(path, sep="\t", index=False)
        paths["wgcna_backend_status"] = write_table(status.assign(backend_id="wgcna.blockwiseModules", reason=reason,
                                                                  analysis_level="skipped"), tables, "wgcna_backend_status")
        return {"status": "skipped", "skip_reason": reason, "artifacts": {"tables": paths}}

    if n_samples < 15:
        return skip(f"insufficient_samples_for_wgcna:have_{n_samples}_need_15")
    if "sample_id" not in metadata or metadata["sample_id"].astype(str).duplicated().any():
        return skip("missing_or_duplicate_metadata_sample_id")
    metadata = metadata.set_index(metadata["sample_id"].astype(str)).reindex(matrix.columns)
    traits, primary, encoding = encode_traits(metadata, design, options)
    paths["wgcna_trait_encoding"] = write_table(encoding, tables, "wgcna_trait_encoding")
    rscript = resolve_rscript("wgcna")
    if not rscript:
        return skip("dependency_missing:Rscript")
    min_size = int(options.get("min_module_size", 30))
    if min_size < 2 or len(matrix.var(axis=1).loc[lambda values: values.gt(0)]) < min_size:
        return skip("too_few_variable_features")
    matrix_path = write_table(matrix.rename_axis("feature_id"), tables, "wgcna_input_matrix", index=True)
    object_path = objects / "wgcna_backend.rds"
    eigengene_path = tables / "wgcna_eigengenes.tsv"
    soft_path = tables / "wgcna_soft_threshold.tsv"
    script = resolve_packaged_asset("scripts", "R", "wgcna_backend.R")
    try:
        completed = subprocess.run(
            [str(rscript), str(script), "--matrix", matrix_path, "--modules", str(module_path),
             "--eigengenes", str(eigengene_path), "--soft-threshold", str(soft_path),
             "--object", str(object_path), "--min-module-size", str(min_size)],
            capture_output=True, text=True, timeout=1800, check=False,
        )
        if completed.returncode:
            (tables / "wgcna_engine.log").write_text(completed.stdout + completed.stderr)
            missing = "there is no package called" in completed.stderr
            return skip("dependency_missing:WGCNA_or_jsonlite" if missing else "r_wgcna_failed")
        payload = json.loads(completed.stdout.strip().splitlines()[-1])
    except (OSError, ValueError, IndexError, subprocess.TimeoutExpired) as exc:
        return skip(f"r_wgcna_failed:{type(exc).__name__}")
    if payload.get("status") != "ready":
        return skip(payload.get("reason", "r_wgcna_not_ready"))

    modules = pd.read_csv(module_path, sep="\t", dtype={"feature_id": str})
    eigengenes = pd.read_csv(eigengene_path, sep="\t", dtype={"sample_id": str}).set_index("sample_id")
    modules, associations, hubs = module_statistics(matrix, modules, eigengenes, traits, primary, int(options.get("top_hubs", 10)))
    modules.to_csv(module_path, sep="\t", index=False)
    associations.to_csv(trait_path, sep="\t", index=False)
    paths["wgcna_hub_genes"] = write_table(hubs, tables, "wgcna_hub_genes")
    paths["wgcna_eigengenes"] = str(eigengene_path)
    paths["wgcna_soft_threshold"] = str(soft_path)
    selections = {name: data["feature_id"] for name, data in modules.loc[modules["module"].ne("grey")].groupby("module")}
    ora = local_ora(config, "wgcna", selections, set(modules["feature_id"])).rename(columns={"selection": "module"})
    paths["wgcna_module_enrichment"] = write_table(ora, tables, "wgcna_module_enrichment")
    warnings = []
    if not len(eigengenes.columns):
        warnings.append("no_non_grey_modules")
    if not len(traits.columns):
        warnings.append("no_usable_traits")
    paths["wgcna_backend_status"] = write_table(pd.DataFrame([dict(
        status="ready", backend_id="wgcna.blockwiseModules", analysis_level=analysis_level,
        softPower=payload["softPower"], n_samples=payload["n_samples"], n_features=len(modules),
        n_modules=len(eigengenes.columns), warning=";".join(warnings))]), tables, "wgcna_backend_status")
    return {"status": "ready", "skip_reason": "", "warnings": warnings, "artifacts": {
        "tables": paths, "figures": _plots(pd.read_csv(soft_path, sep="\t"), associations, figures),
        "objects": {"wgcna_rds": str(object_path)},
    }}
