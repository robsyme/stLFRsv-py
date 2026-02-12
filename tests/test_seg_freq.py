from stlfrsv.stats import compute_segment_frequency


def test_basic_frequency():
    segment_lengths_per_barcode = [[10000], [10000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert 5000 in freq
    assert freq[5000] > 0
    assert freq[5000] <= 1.0


def test_frequency_decreases_with_distance():
    segment_lengths_per_barcode = [[20000], [20000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert freq[5000] > freq[15000]


def test_frequency_zero_beyond_segments():
    segment_lengths_per_barcode = [[5000], [5000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert freq.get(10000, 0) == 0
