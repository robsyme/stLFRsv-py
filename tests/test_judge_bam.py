import numpy as np
from stlfrsv.judge import build_contact_matrix

def test_build_contact_matrix_shape():
    barcode_positions_a = {1: [100, 200], 2: [150], 3: [300]}
    barcode_positions_b = {1: [5000], 2: [5100, 5200], 4: [5300]}
    matrix = build_contact_matrix(barcode_positions_a, barcode_positions_b, center_a=200, center_b=5100, window=5000, bin_size=500)
    expected_bins = 2 * 5000 // 500
    assert matrix.shape == (expected_bins, expected_bins)

def test_shared_barcodes_produce_signal():
    barcode_positions_a = {1: [200]}
    barcode_positions_b = {1: [5100]}
    matrix = build_contact_matrix(barcode_positions_a, barcode_positions_b, center_a=200, center_b=5100, window=5000, bin_size=500)
    assert matrix.sum() > 0
