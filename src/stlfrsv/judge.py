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
