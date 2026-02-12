"""Statistical helpers replacing R calls in the original pipeline."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class AutoParams:
    bin_size: int
    merge_distance: int
    gap_size: int


def fit_gap_distribution(
    gaps: np.ndarray,
    read_len: int = 100,
    max_len: int = 400_000,
) -> tuple[float, float, float]:
    """Compute quantiles from gap distances (replaces R quantile calls).

    Filters gaps to [read_len, max_len], then returns 65th, 93rd, 98th percentiles.
    """
    filtered = gaps[(gaps > read_len) & (gaps < max_len)]
    q65 = float(np.quantile(filtered, 0.65))
    q93 = float(np.quantile(filtered, 0.93))
    q98 = float(np.quantile(filtered, 0.98))
    return q65, q93, q98


def compute_auto_params(q65: float, q93: float, q98: float) -> AutoParams:
    """Derive bin_size, merge_distance, gap_size from quantiles.

    Mirrors the R-based auto-detection in LFR-sv.pl lines 249-251.
    """
    bin_size = int(q65 / 100 + 0.5) * 100
    merge_distance = int(q93 / q65 + 0.5)
    gap_size = int(q98 / 100 + 0.5) * 100
    return AutoParams(bin_size=bin_size, merge_distance=merge_distance, gap_size=gap_size)


def compute_segment_frequency(
    segment_lengths_per_barcode: list[list[int]],
    bin_size: int,
    max_len: int = 400_000,
    bin_ratio: float = 0.65,
) -> dict[int, float]:
    """Compute expected barcode overlap probability by genomic distance.

    For each barcode, calculates the fraction of total segment length that
    extends beyond each distance threshold. Averages across barcodes and
    scales by bin_ratio. Used to distinguish true SV signal from expected
    barcode spread.
    """
    accum: dict[int, list] = {}

    for seg_lengths in segment_lengths_per_barcode:
        sorted_lens = sorted(seg_lengths)
        total_len = sum(sorted_lens)
        if total_len == 0:
            continue

        for dist in range(bin_size, max_len + 1, bin_size):
            excess = sum(max(0, l - dist) for l in sorted_lens)
            ratio = excess / total_len

            if dist not in accum:
                accum[dist] = [0.0, 0]
            accum[dist][0] += ratio
            accum[dist][1] += 1

    freq: dict[int, float] = {}
    for dist, (total_ratio, count) in sorted(accum.items()):
        freq[dist] = (total_ratio / count) * bin_ratio

    return freq
