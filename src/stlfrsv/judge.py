"""Stage 5: Quality judgment of SV links using heatmap analysis."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import ranksums


@dataclass
class HeatmapResult:
    score: float
    status: str


def _quadrants(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    mid = matrix.shape[0] // 2
    q1 = matrix[:mid, :mid]
    q2 = matrix[:mid, mid:]
    q3 = matrix[mid:, :mid]
    q4 = matrix[mid:, mid:]
    return q1, q2, q3, q4


def score_heatmap(matrix: np.ndarray, sv_type: str, pass_threshold: float = 20.0) -> HeatmapResult:
    """Score a barcode contact matrix for SV signal strength (Stage 5).

    Splits the matrix into quadrants and uses the Wilcoxon rank-sum test
    to compare signal quadrants (expected elevated for the SV type) against
    noise quadrants. Returns a HeatmapResult with score and PASS/FAIL status.
    """
    q1, q2, q3, q4 = _quadrants(matrix)

    match sv_type:
        case "DEL":
            signal = np.concatenate([q1.ravel(), q4.ravel()])
            noise = np.concatenate([q2.ravel(), q3.ravel()])
        case "DUP":
            signal = np.concatenate([q2.ravel(), q3.ravel()])
            noise = np.concatenate([q1.ravel(), q4.ravel()])
        case "INV":
            signal = np.concatenate([q1.ravel(), q3.ravel()])
            noise = np.concatenate([q2.ravel(), q4.ravel()])
        case _:
            signal = np.concatenate([q1.ravel(), q4.ravel()])
            noise = np.concatenate([q2.ravel(), q3.ravel()])

    score = 0.0

    if signal.std() > 0 or noise.std() > 0:
        stat, pvalue = ranksums(signal, noise)
        if pvalue < 1e-5:
            score += 25.0
        elif pvalue < 1e-2:
            score += 15.0
        elif pvalue < 0.05:
            score += 5.0
        elif pvalue > 0.5:
            score -= 15.0

    if np.mean(signal) > np.mean(noise) * 1.5:
        score += 5.0
    elif np.mean(signal) <= np.mean(noise):
        score -= 10.0

    status = "PASS" if score >= pass_threshold else "FAIL"
    return HeatmapResult(score=score, status=status)


def build_contact_matrix(
    barcode_positions_a: dict[int, list[int]],
    barcode_positions_b: dict[int, list[int]],
    center_a: int,
    center_b: int,
    window: int,
    bin_size: int,
) -> np.ndarray:
    """Build a 2D barcode contact matrix around two breakpoint positions.

    For each barcode present in both regions, increments the matrix cell
    at the binned positions of that barcode's reads. The resulting matrix
    is n_bins x n_bins where n_bins = 2 * window / bin_size.
    """
    n_bins = 2 * window // bin_size
    matrix = np.zeros((n_bins, n_bins), dtype=int)
    start_a = center_a - window
    start_b = center_b - window
    shared_barcodes = set(barcode_positions_a.keys()) & set(barcode_positions_b.keys())
    for bc in shared_barcodes:
        for pos_a in barcode_positions_a[bc]:
            bin_a = (pos_a - start_a) // bin_size
            if not (0 <= bin_a < n_bins):
                continue
            for pos_b in barcode_positions_b[bc]:
                bin_b = (pos_b - start_b) // bin_size
                if not (0 <= bin_b < n_bins):
                    continue
                matrix[bin_a, bin_b] += 1
    return matrix
