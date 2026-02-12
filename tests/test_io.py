import pytest
from stlfrsv.io import parse_barcode, encode_barcode, BARCODE_ZERO


def test_parse_barcode_standard():
    assert parse_barcode("readname#100_200_300") == encode_barcode(100, 200, 300)


def test_parse_barcode_encoding():
    bc = encode_barcode(100, 200, 300)
    assert bc == (100 << 40) | (200 << 20) | 300


def test_parse_barcode_zero_returns_none():
    """Barcode 0_0_0 means unassigned, should return None."""
    assert parse_barcode("readname#0_0_0") is None


def test_parse_barcode_no_hash_raises():
    with pytest.raises(ValueError):
        parse_barcode("readname_without_hash")


def test_barcode_zero_constant():
    assert BARCODE_ZERO == 0


def test_parse_barcode_large_values():
    bc = encode_barcode(1048575, 1048575, 1048575)  # max 20-bit value
    assert bc == (1048575 << 40) | (1048575 << 20) | 1048575
