# tests/test_stats.py
import numpy as np
from stlfrsv.stats import fit_gap_distribution, compute_auto_params


def test_fit_gap_distribution():
    """Given gap distances, fit lognormal and return quantiles."""
    rng = np.random.default_rng(42)
    # Simulate gap distances from a lognormal(8, 1) ~ median ~3000
    gaps = rng.lognormal(mean=8.0, sigma=1.0, size=10000).astype(int)
    q65, q93, q98 = fit_gap_distribution(gaps, read_len=100, max_len=400000)
    # Quantiles should be reasonable (not exact due to randomness, but bounded)
    assert 100 < q65 < 400000
    assert q65 < q93 < q98


def test_compute_auto_params():
    """Auto params: bin from q65, merge from q65/q93, gap from q98."""
    params = compute_auto_params(q65=5000.0, q93=15000.0, q98=30000.0)
    assert params.bin_size == 5000  # round to nearest 100
    assert params.merge_distance == 3  # int(q93/q65 + 0.5)
    assert params.gap_size == 30000  # round to nearest 100


def test_compute_auto_params_rounding():
    params = compute_auto_params(q65=5432.0, q93=14567.0, q98=29876.0)
    assert params.bin_size == 5400  # int(5432/100+0.5)*100
    assert params.merge_distance == 3  # int(14567/5432+0.5)
    assert params.gap_size == 29900  # int(29876/100+0.5)*100
