"""Streaming metrics for 10x ATAC BED fragments and local TSS references."""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from ultimate.multiomics_inputs import parse_interval, read_tss_reference

WINDOW = 2000
CENTER = 50
FLANK = 100
MAX_LENGTH = 1000
CHUNK_SIZE = 50_000


def _ratio(numerator, denominator):
    return np.divide(numerator, denominator, out=np.full(np.shape(numerator), np.nan, dtype=float), where=denominator > 0)


@dataclass
class FragmentMetrics:
    counts: np.ndarray
    in_peaks: np.ndarray
    length_counts: np.ndarray
    tss_center: np.ndarray
    tss_flank: np.ndarray
    profile: np.ndarray
    fragment_status: str
    frip_status: str
    tss_status: str
    sampled: bool = False
    read_support: int = 0

    @property
    def frip(self):
        return _ratio(self.in_peaks, self.counts) if self.frip_status == "computed_from_fragments" else np.full(len(self.counts), np.nan)

    @property
    def tss(self):
        return _ratio(self.tss_center / (2 * CENTER + 1), self.tss_flank / (2 * FLANK))


def _peak_intervals(peaks: list[str]) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    by_chrom = defaultdict(list)
    for peak in peaks:
        interval = parse_interval(peak)
        if interval:
            chrom, start, end = interval
            by_chrom[chrom].append((start, end))
    result = {}
    for chrom, intervals in by_chrom.items():
        starts, ends = np.asarray(sorted(intervals), dtype=np.int64).T
        result[chrom] = starts, np.maximum.accumulate(ends)
    return result


def measure_fragments(
    path: Path | None, barcodes: list[str], peaks: list[str], tss_path: Path, max_records: int | None = None,
) -> FragmentMetrics:
    if max_records is not None and max_records < 1:
        raise ValueError("max_fragment_records_must_be_positive")
    size = len(barcodes)
    metrics = FragmentMetrics(
        np.zeros(size, dtype=np.int64), np.zeros(size, dtype=np.int64),
        np.zeros(MAX_LENGTH + 2, dtype=np.int64), np.zeros(size, dtype=np.int64),
        np.zeros(size, dtype=np.int64), np.zeros(2 * WINDOW + 1, dtype=np.int64),
        "missing_fragments", "handoff_fragments_required", "handoff_fragments_required",
    )
    if path is None or not path.is_file():
        return metrics

    peak_intervals = _peak_intervals(peaks)
    tss_by_chrom = {}
    tss_status = "missing_tss_reference"
    if tss_path.is_file():
        try:
            reference = read_tss_reference(tss_path)
        except (ValueError, OSError):
            tss_status = "invalid_tss_reference"
        else:
            for chrom, features in reference.drop_duplicates(["chrom", "tss", "strand"]).groupby("chrom", sort=False):
                features = features.sort_values("tss")
                tss_by_chrom[chrom] = features["tss"].to_numpy(), np.where(features["strand"] == "+", 1, -1)
            tss_status = "no_tss_window_insertions"

    barcode_index = {barcode: index for index, barcode in enumerate(barcodes)}
    rows = defaultdict(list)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    accepted = 0
    with opener(path, "rt") as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 5:
                raise ValueError(f"invalid_fragment_columns:line={line_number}")
            chrom, start, end, barcode, support = fields
            index = barcode_index.get(barcode)
            if index is None:
                continue
            start, end, support = int(start), int(end), int(support)
            if start < 0 or end <= start or support < 1:
                raise ValueError(f"invalid_fragment_record:line={line_number}")
            if max_records is not None and accepted == max_records:
                metrics.sampled = True
                break
            accepted += 1
            rows[chrom].append((start, end, index, support))
            if accepted % CHUNK_SIZE == 0:
                _accumulate(rows, metrics, peak_intervals, tss_by_chrom)
                rows.clear()
    _accumulate(rows, metrics, peak_intervals, tss_by_chrom)
    metrics.fragment_status = "computed_from_fragments" if accepted else "no_matching_fragment_barcodes"
    if accepted and peak_intervals:
        metrics.frip_status = "computed_from_fragments"
    else:
        metrics.frip_status = "no_matching_fragment_barcodes" if not accepted else "missing_peak_coordinates"
    if metrics.profile[-FLANK:].sum() + metrics.profile[:FLANK].sum():
        metrics.tss_status = "computed_from_fragments"
    elif metrics.profile.sum():
        metrics.tss_status = "no_tss_flank_insertions"
    else:
        metrics.tss_status = tss_status
    return metrics


def _accumulate(rows, metrics, peak_intervals, tss_by_chrom):
    for chrom, records in rows.items():
        starts, ends, cells, support = np.asarray(records, dtype=np.int64).T
        metrics.counts += np.bincount(cells, minlength=len(metrics.counts))
        metrics.read_support += int(support.sum())
        lengths = np.minimum(ends - starts, MAX_LENGTH + 1)
        metrics.length_counts += np.bincount(lengths, minlength=len(metrics.length_counts))
        if chrom in peak_intervals:
            peak_starts, peak_max_ends = peak_intervals[chrom]
            prior = np.searchsorted(peak_starts, ends, side="left") - 1
            hits = (prior >= 0) & (peak_max_ends[np.maximum(prior, 0)] > starts)
            metrics.in_peaks += np.bincount(cells[hits], minlength=len(metrics.counts))
        if chrom in tss_by_chrom:
            positions, strands = tss_by_chrom[chrom]
            _accumulate_tss(starts, cells, positions, strands, metrics)
            _accumulate_tss(ends - 1, cells, positions, strands, metrics)


def _accumulate_tss(cuts, cells, positions, strands, metrics):
    first = np.searchsorted(positions, cuts - WINDOW, side="left")
    last = np.searchsorted(positions, cuts + WINDOW, side="right")
    counts = last - first
    sites = np.repeat(np.arange(len(cuts)), counts)
    if not sites.size:
        return
    offset = np.arange(len(sites)) - np.repeat(np.cumsum(counts) - counts, counts)
    tss = first[sites] + offset
    relative = (cuts[sites] - positions[tss]) * strands[tss]
    metrics.profile += np.bincount(relative + WINDOW, minlength=len(metrics.profile))
    distance = np.abs(relative)
    metrics.tss_center += np.bincount(cells[sites[distance <= CENTER]], minlength=len(metrics.counts))
    metrics.tss_flank += np.bincount(cells[sites[distance > WINDOW - FLANK]], minlength=len(metrics.counts))


def fragment_length_table(metrics: FragmentMetrics) -> pd.DataFrame:
    lengths = np.arange(len(metrics.length_counts))
    categories = np.select(
        [lengths < 147, lengths < 294, lengths < 441], ["NFR", "mononucleosome", "dinucleosome"],
        default="other",
    )
    return pd.DataFrame({
        "fragment_length_bp": lengths, "overflow_bin": lengths > MAX_LENGTH, "fragment_class": categories,
        "fragment_count": metrics.length_counts, "fraction": metrics.length_counts / metrics.length_counts.sum(),
    })


def tss_profile_table(metrics: FragmentMetrics) -> pd.DataFrame:
    flank_mean = (metrics.profile[:FLANK].sum() + metrics.profile[-FLANK:].sum()) / (2 * FLANK)
    return pd.DataFrame({
        "distance_bp": np.arange(-WINDOW, WINDOW + 1),
        "insertion_count": metrics.profile,
        "normalized_enrichment": _ratio(metrics.profile, flank_mean),
    })
