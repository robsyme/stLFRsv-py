from stlfrsv.models import Segment, Cluster
from stlfrsv.cluster import cluster_segments


def test_basic_clustering():
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=1100, end=5900, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    l_clusters = [c for c in clusters if c.orientation == "L"]
    r_clusters = [c for c in clusters if c.orientation == "R"]
    assert len(l_clusters) >= 1
    assert len(r_clusters) >= 1


def test_different_chroms_separate():
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr2", start=1000, end=6000, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    chroms = {c.chrom for c in clusters}
    assert chroms == {"chr1", "chr2"}


def test_distant_segments_separate_clusters():
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=2000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=100000, end=110000, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    l_clusters = [c for c in clusters if c.orientation == "L"]
    assert len(l_clusters) == 2


def test_cluster_position_is_bin_aligned():
    segs = [
        Segment(barcode=1, chrom="chr1", start=3456, end=8765, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    for c in clusters:
        assert c.position % 5000 == 0


def test_cluster_segments_attached():
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=1100, end=6100, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    l_clusters = [c for c in clusters if c.orientation == "L"]
    assert any(len(c.segments) == 2 for c in l_clusters)
