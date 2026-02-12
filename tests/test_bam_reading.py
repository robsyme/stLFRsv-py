"""Tests for BAM -> ReadPair conversion.

Uses pysam to create a minimal in-memory BAM for testing.
"""
import pysam
import pytest
from pathlib import Path
from stlfrsv.io import read_pairs_from_bam
from stlfrsv.segment import ReadPair


@pytest.fixture
def mini_bam(tmp_path: Path) -> Path:
    """Create a minimal BAM file with barcode-tagged reads."""
    bam_path = tmp_path / "test.bam"
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 1000000},
            {"SN": "chr2", "LN": 500000},
        ],
    })
    unsorted_path = tmp_path / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted_path), "wb", header=header) as outf:
        # Proper pair on chr1 barcode 1_2_3
        a = pysam.AlignedSegment(header)
        a.query_name = "read1#1_2_3"
        a.reference_id = 0
        a.reference_start = 100
        a.next_reference_id = 0
        a.next_reference_start = 200
        a.template_length = 200
        a.mapping_quality = 60
        a.query_sequence = "A" * 100
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.flag = 0x1 | 0x2 | 0x40  # paired, proper pair, read1
        outf.write(a)

        # Proper pair on chr1 barcode 1_2_3 (different position)
        b = pysam.AlignedSegment(header)
        b.query_name = "read2#1_2_3"
        b.reference_id = 0
        b.reference_start = 300
        b.next_reference_id = 0
        b.next_reference_start = 400
        b.template_length = 200
        b.mapping_quality = 60
        b.query_sequence = "A" * 100
        b.query_qualities = pysam.qualitystring_to_array("I" * 100)
        b.flag = 0x1 | 0x2 | 0x40
        outf.write(b)

        # Read with barcode 0_0_0 (should be skipped)
        c = pysam.AlignedSegment(header)
        c.query_name = "read3#0_0_0"
        c.reference_id = 0
        c.reference_start = 500
        c.next_reference_id = 0
        c.next_reference_start = 600
        c.template_length = 200
        c.mapping_quality = 60
        c.query_sequence = "A" * 100
        c.query_qualities = pysam.qualitystring_to_array("I" * 100)
        c.flag = 0x1 | 0x2 | 0x40
        outf.write(c)

    pysam.sort("-o", str(bam_path), str(unsorted_path))
    pysam.index(str(bam_path))
    return bam_path


def test_read_pairs_from_bam(mini_bam: Path):
    pairs = read_pairs_from_bam(str(mini_bam), max_insert_size=900)
    assert len(pairs) == 2
    assert all(isinstance(p, ReadPair) for p in pairs)
    assert pairs[0].barcode == pairs[1].barcode


def test_read_pairs_skip_zero_barcode(mini_bam: Path):
    pairs = read_pairs_from_bam(str(mini_bam), max_insert_size=900)
    # 0_0_0 barcode should be filtered out
    assert len(pairs) == 2
