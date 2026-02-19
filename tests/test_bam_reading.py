"""Tests for BAM -> ReadPair conversion.

Uses pysam to create a minimal in-memory BAM for testing.
"""
import os
import time

import pysam
import pytest
from pathlib import Path
from stlfrsv.io import ensure_bam_index, read_pairs_from_bam
from stlfrsv.segment import ReadPair


def _write_test_bam(tmp_path: Path, *, sort: bool = True) -> Path:
    """Write a minimal BAM with barcode-tagged reads (no index).

    If *sort* is True the BAM is coordinate-sorted; otherwise it is left
    unsorted so that ``pysam.index()`` will fail.
    """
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

    if sort:
        pysam.sort("-o", str(bam_path), str(unsorted_path))
    else:
        # Write reads in reverse order so the file is genuinely unsorted.
        unsorted_header = pysam.AlignmentHeader.from_dict({
            "HD": {"VN": "1.6", "SO": "unsorted"},
            "SQ": [
                {"SN": "chr1", "LN": 1000000},
                {"SN": "chr2", "LN": 500000},
            ],
        })
        with pysam.AlignmentFile(str(bam_path), "wb", header=unsorted_header) as out:
            with pysam.AlignmentFile(str(unsorted_path), "rb") as inp:
                reads = list(inp.fetch(until_eof=True))
                for r in reversed(reads):
                    out.write(r)

    return bam_path


@pytest.fixture
def mini_bam(tmp_path: Path) -> Path:
    """Create a minimal sorted and indexed BAM file."""
    bam_path = _write_test_bam(tmp_path, sort=True)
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


# --- ensure_bam_index tests ---


def test_auto_index_creation(tmp_path: Path):
    """A sorted BAM without an index should be indexed automatically."""
    bam_path = _write_test_bam(tmp_path, sort=True)
    index_path = Path(str(bam_path) + ".bai")
    assert not index_path.exists()

    pairs = read_pairs_from_bam(str(bam_path), max_insert_size=900)

    assert index_path.exists()
    assert len(pairs) == 2


def test_existing_index_not_recreated(tmp_path: Path):
    """An existing index should not be overwritten."""
    bam_path = _write_test_bam(tmp_path, sort=True)
    pysam.index(str(bam_path))
    index_path = Path(str(bam_path) + ".bai")
    assert index_path.exists()

    original_mtime = index_path.stat().st_mtime
    # Ensure filesystem timestamp granularity can detect a change.
    time.sleep(0.05)

    read_pairs_from_bam(str(bam_path), max_insert_size=900)

    assert index_path.stat().st_mtime == original_mtime


def test_unsorted_bam_gives_clear_error(tmp_path: Path):
    """An unsorted BAM should produce a SystemExit with a helpful message."""
    bam_path = _write_test_bam(tmp_path, sort=False)

    with pytest.raises(SystemExit, match="coordinate-sorted"):
        ensure_bam_index(str(bam_path))
