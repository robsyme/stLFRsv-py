import numpy as np
from stlfrsv.judge import score_heatmap, HeatmapResult


def test_strong_del_signal():
    rng = np.random.default_rng(42)
    matrix = rng.poisson(lam=1, size=(20, 20))
    matrix[:10, :10] += 20
    matrix[10:, 10:] += 20
    result = score_heatmap(matrix, sv_type="DEL")
    assert result.score > 0
    assert result.status in ("PASS", "FAIL")


def test_no_signal_low_score():
    matrix = np.ones((20, 20), dtype=int) * 5
    result = score_heatmap(matrix, sv_type="DEL")
    assert result.score <= 0


def test_heatmap_result_fields():
    matrix = np.ones((20, 20), dtype=int)
    result = score_heatmap(matrix, sv_type="DEL")
    assert isinstance(result, HeatmapResult)
    assert hasattr(result, "score")
    assert hasattr(result, "status")
