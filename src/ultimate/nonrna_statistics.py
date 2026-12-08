"""Finite-observation tests shared by the non-RNA bulk workflows."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from ultimate.enrichment_backend import _read_gmt, _resolve_gmt_paths


def fdr(values: pd.Series) -> pd.Series:
    adjusted = pd.Series(np.nan, index=values.index, dtype=float)
    finite = values.notna().to_numpy()
    if finite.any():
        adjusted.iloc[finite] = stats.false_discovery_control(values.iloc[finite].to_numpy(dtype=float))
    return adjusted


def correlation(left, right, method="pearson", min_samples=3):
    left, right = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    keep = np.isfinite(left) & np.isfinite(right)
    n = int(keep.sum())
    if n < min_samples or np.ptp(left[keep]) == 0 or np.ptp(right[keep]) == 0:
        return np.nan, np.nan, n
    test = stats.spearmanr if method == "spearman" else stats.pearsonr
    result = test(left[keep], right[keep])
    return float(result.statistic), float(result.pvalue), n


def local_ora(config, module, selections, background):
    """One-sided hypergeometric tests over the measured feature universe."""
    sets = {}
    module_cfg = (config.get("modules") or {}).get(module) or {}
    for path in _resolve_gmt_paths(config, module_cfg, module):
        sets.update(_read_gmt(path))
    rows = []
    for label, selected in selections.items():
        selected = set(selected) & background
        if not selected:
            continue
        for term, genes in sets.items():
            measured = set(genes) & background
            if len(measured) < 3:
                continue
            overlap = selected & measured
            pvalue = stats.hypergeom.sf(len(overlap) - 1, len(background), len(measured), len(selected))
            rows.append((label, term, len(background), len(selected), len(measured), len(overlap),
                         ",".join(sorted(overlap)), pvalue))
    frame = pd.DataFrame(rows, columns=["selection", "term", "background_size", "selection_size",
                                       "gene_set_size", "overlap_size", "overlap_genes", "pvalue"])
    frame["padj"] = fdr(frame["pvalue"])
    frame["method"] = "hypergeometric_ORA_BH"
    frame["status"] = "ready"
    if frame.empty:
        reason = "no_testable_gene_sets_or_selected_features" if sets else "missing_local_gmt"
        return pd.DataFrame([{"status": "skipped", "reason": reason}])
    return frame.sort_values(["padj", "pvalue", "selection", "term"])


def write_table(frame: pd.DataFrame, directory: Path, key: str, *, index=False) -> str:
    path = directory / f"{key}.tsv"
    frame.to_csv(path, sep="\t", index=index)
    return str(path)
