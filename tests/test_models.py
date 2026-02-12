from stlfrsv.models import Segment, Cluster, Link, SVEvent


def test_segment_creation():
    seg = Segment(barcode=123, chrom="chr1", start=1000, end=2000, read_count=10, seg_index=0)
    assert seg.barcode == 123
    assert seg.chrom == "chr1"
    assert seg.length == 1000


def test_cluster_creation():
    seg = Segment(barcode=1, chrom="chr1", start=100, end=200, read_count=5, seg_index=0)
    cluster = Cluster(cluster_id=0, chrom="chr1", position=100, orientation="L", segments=[seg])
    assert cluster.cluster_id == 0
    assert len(cluster.segments) == 1
    assert cluster.barcode_count == 1


def test_cluster_barcodes():
    s1 = Segment(barcode=1, chrom="chr1", start=100, end=200, read_count=5, seg_index=0)
    s2 = Segment(barcode=2, chrom="chr1", start=150, end=250, read_count=3, seg_index=0)
    s3 = Segment(barcode=1, chrom="chr1", start=300, end=400, read_count=4, seg_index=1)
    cluster = Cluster(cluster_id=0, chrom="chr1", position=100, orientation="L", segments=[s1, s2, s3])
    assert cluster.barcodes == {1, 2}
    assert cluster.barcode_count == 2


def test_link_sv_type_del():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "DEL"


def test_link_sv_type_dup():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="L", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="R", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "DUP"


def test_link_sv_type_inv():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="R", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "INV"


def test_link_sv_type_tra():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr2", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "TRA"


def test_sv_event_creation():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10, score=25.0)
    event = SVEvent(event_id="S1", links=[link])
    assert event.sv_type == "DEL"
    assert event.chrom_a == "chr1"
    assert event.pos_a == 1000
    assert event.chrom_b == "chr1"
    assert event.pos_b == 50000
    assert event.quality == 25.0
