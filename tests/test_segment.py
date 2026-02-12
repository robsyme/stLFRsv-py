# tests/test_segment.py
from stlfrsv.segment import segment_reads, ReadPair
from stlfrsv.models import Segment


def test_single_barcode_single_segment():
    """All reads from one barcode on one chrom, no large gaps -> one segment."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=300),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 1
    assert segments[0].barcode == 1
    assert segments[0].start == 100
    assert segments[0].end == 300
    assert segments[0].read_count == 3


def test_single_barcode_gap_splits():
    """Large gap splits barcode into two segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].end == 200
    assert segments[1].start == 10000


def test_different_chroms_split():
    """Reads on different chromosomes form separate segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr2", mid_pos=100),
        ReadPair(barcode=1, chrom="chr2", mid_pos=200),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].chrom == "chr1"
    assert segments[1].chrom == "chr2"


def test_min_barcode_reads_filter():
    """Barcode with too few reads is excluded entirely."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=5, min_segment_reads=1)
    assert len(segments) == 0


def test_min_segment_reads_filter():
    """Segment with too few reads after gap split is excluded."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=300),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),  # alone after gap
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 1  # only the first group passes


def test_multiple_barcodes():
    """Multiple barcodes each produce independent segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=2, chrom="chr1", mid_pos=500),
        ReadPair(barcode=2, chrom="chr1", mid_pos=600),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].barcode == 1
    assert segments[1].barcode == 2


def test_seg_index_increments():
    """Segments within a barcode get sequential indices."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert segments[0].seg_index == 0
    assert segments[1].seg_index == 1
