"""Sparse same-barcode peak–gene association within local genomic windows."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from ultimate.multiomics_inputs import parse_interval, read_tss_reference

CIS_WINDOW_BP = 250_000
N_GENES_CIS = 300
N_TRANS_FEATURES = 30
PAIR_BATCH_SIZE = 512
METHOD = "pearson_correlation_log1p_library_normalized"


def _normalized_columns(matrix, features: np.ndarray):
    from scipy import sparse

    library = np.asarray(matrix.sum(axis=1), dtype=float).reshape(-1)
    factors = np.divide(10_000.0, library, out=np.zeros_like(library), where=library > 0)
    values = sparse.csr_matrix(matrix[:, features], dtype=np.float64)
    values = values.multiply(factors[:, None]).tocsc()
    np.log1p(values.data, out=values.data)
    return values


def _variance_terms(values):
    totals = np.asarray(values.sum(axis=0)).ravel()
    squares = np.asarray(values.power(2).sum(axis=0)).ravel()
    return totals, np.sqrt(np.maximum(0.0, squares - totals**2 / values.shape[0]))


def _reference_lookup(path: Path | None) -> dict[str, tuple[str, int]]:
    if path is None or not path.is_file():
        return {}
    reference = read_tss_reference(path)
    reference["stable_id"] = reference.gene.str.split(".").str[0]
    ids = reference.drop_duplicates(["stable_id", "chrom", "tss"]).drop_duplicates("stable_id", keep=False)
    lookup = {row.stable_id: (row.chrom, row.tss) for row in ids.itertuples()}
    if "gene_name" in reference:
        names = reference.dropna(subset=["gene_name"]).drop_duplicates(["gene_name", "chrom", "tss"])
        lookup.update({row.gene_name: (row.chrom, row.tss) for row in names.drop_duplicates("gene_name", keep=False).itertuples()})
    return lookup


def _gene_coordinates(data, reference_path):
    reference = _reference_lookup(reference_path)
    genes = data["rna_features"]
    identifiers = data.get("rna_ids", genes)
    supplied = data.get("rna_tss", [None] * len(genes))
    intervals = data.get("rna_intervals", [""] * len(genes))
    coordinates = {}
    for index, (name, identifier, tss, value) in enumerate(zip(genes, identifiers, supplied, intervals)):
        interval = parse_interval(value)
        ref = reference.get(identifier.split(".")[0]) or reference.get(name)
        if ref and (interval is None or interval[0] == ref[0]):
            coordinates[index] = (*ref, "local_tss_reference")
        elif tss is not None:
            coordinates[index] = (*tss, "h5mu_var_tss")
        elif interval:
            chrom, start, end = interval
            coordinates[index] = (chrom, (start + end - 1) // 2, "tss_interval_midpoint")
    return coordinates


def _peaks_by_chrom(data, allowed):
    peaks = data["atac_features"]
    intervals = data.get("atac_intervals", [""] * len(peaks))
    by_chrom = defaultdict(list)
    for index in allowed:
        entry = parse_interval(intervals[index]) or parse_interval(peaks[index])
        if entry:
            chrom, start, end = entry
            by_chrom[chrom].append(((start + end - 1) // 2, index))
    result = {}
    for chrom, items in by_chrom.items():
        midpoints, indices = np.asarray(sorted(items), dtype=np.int64).T
        result[chrom] = midpoints, indices
    return result


def _most_abundant(matrix, candidates, n_features):
    counts = np.asarray(matrix.sum(axis=0), dtype=float).ravel()
    return candidates[np.argsort(-counts[candidates], kind="stable")[:n_features]]


def peak_gene_associations(
    data: dict, *, reference: Path | None = None, window: int = CIS_WINDOW_BP,
) -> tuple[pd.DataFrame, str, int]:
    """Test variable features sharing nonzero libraries in both modalities."""
    from scipy import special, stats

    if window < 1:
        raise ValueError("cis_window_bp_must_be_positive")
    raw_rna, raw_atac = data["rna"], data["atac"]
    paired = (np.asarray(raw_rna.sum(axis=1)).ravel() > 0) & (np.asarray(raw_atac.sum(axis=1)).ravel() > 0)
    n_cells = int(paired.sum())
    if n_cells < 3:
        return pd.DataFrame(), "insufficient_paired_libraries", n_cells
    rna, atac = raw_rna[paired], raw_atac[paired]
    min_cells = min(10, max(2, int(np.ceil(n_cells * 0.01))))
    expressed = np.flatnonzero(np.asarray((rna > 0).sum(axis=0)).ravel() >= min_cells)
    accessible = np.flatnonzero(np.asarray((atac > 0).sum(axis=0)).ravel() >= min_cells)
    gene_coords = _gene_coordinates(data, reference)
    peak_coords = _peaks_by_chrom(data, accessible)
    cis = bool(gene_coords and peak_coords)
    scope = "cis_window" if cis else "trans_top_features_no_coords"
    if cis:
        expressed = np.array([index for index in expressed if index in gene_coords], dtype=int)
        genes = _most_abundant(rna, expressed, N_GENES_CIS)
    else:
        genes = _most_abundant(rna, expressed, N_TRANS_FEATURES)
        accessible = _most_abundant(atac, accessible, N_TRANS_FEATURES)
    if not genes.size or not accessible.size:
        return pd.DataFrame(), scope, n_cells

    atac_columns = np.full(atac.shape[1], -1, dtype=int)
    atac_columns[accessible] = np.arange(len(accessible))
    rna = _normalized_columns(rna, genes)
    atac = _normalized_columns(atac, accessible)
    rna_sum, rna_norm = _variance_terms(rna)
    atac_sum, atac_norm = _variance_terms(atac)
    symbols = data["rna_features"]
    gene_ids = data.get("rna_ids", symbols)
    peak_ids = np.asarray(data.get("atac_ids", data["atac_features"]))
    frames = []
    for gene_column, index in enumerate(genes):
        if rna_norm[gene_column] <= 1e-10:
            continue
        if cis:
            chrom, tss, source = gene_coords[index]
            if chrom not in peak_coords:
                continue
            midpoints, peak_indices = peak_coords[chrom]
            left = np.searchsorted(midpoints, tss - window, side="left")
            right = np.searchsorted(midpoints, tss + window, side="right")
            positions = atac_columns[peak_indices[left:right]]
            distances = midpoints[left:right] - tss
        else:
            chrom, source = "", "unavailable"
            positions = np.arange(atac.shape[1])
            distances = np.full(len(positions), np.nan)
        variable = atac_norm[positions] > 1e-10
        positions, distances = positions[variable], distances[variable]
        for start in range(0, len(positions), PAIR_BATCH_SIZE):
            current = positions[start:start + PAIR_BATCH_SIZE]
            products = (atac[:, current].T @ rna[:, gene_column]).toarray().ravel()
            covariance = products - atac_sum[current] * rna_sum[gene_column] / n_cells
            correlation = np.clip(covariance / (atac_norm[current] * rna_norm[gene_column]), -1.0, 1.0)
            shape = n_cells / 2.0 - 1
            pvalues = 2 * special.betainc(shape, shape, (1 - np.abs(correlation)) / 2)
            frames.append(pd.DataFrame({
                "peak_id": peak_ids[accessible[current]], "gene_id": gene_ids[index], "gene_symbol": symbols[index],
                "chrom": chrom, "distance_to_tss": distances[start:start + PAIR_BATCH_SIZE],
                "correlation": correlation, "abs_correlation": np.abs(correlation), "pvalue": pvalues,
                "linkage_scope": scope, "tss_source": source,
            }))
    if not frames:
        return pd.DataFrame(), scope, n_cells
    links = pd.concat(frames, ignore_index=True)
    links["fdr"] = stats.false_discovery_control(links["pvalue"].to_numpy(), method="bh")
    return links.sort_values(["fdr", "pvalue", "abs_correlation", "gene_id", "peak_id"],
                             ascending=[True, True, False, True, True], ignore_index=True), scope, n_cells
