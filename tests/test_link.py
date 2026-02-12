from stlfrsv.models import Segment, Cluster, Link
from stlfrsv.link import find_links


def _make_cluster(cid, chrom, pos, ori, barcodes):
    segs = [
        Segment(barcode=bc, chrom=chrom, start=pos - 100, end=pos + 100, read_count=5, seg_index=i)
        for i, bc in enumerate(barcodes)
    ]
    return Cluster(cluster_id=cid, chrom=chrom, position=pos, orientation=ori, segments=segs)


def test_shared_barcodes_detected():
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 1
    assert links[0].shared_barcodes == 3


def test_below_min_shared_filtered():
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5])
    links = find_links([c1, c2], min_shared=5, min_sv_size=20000)
    assert len(links) == 0


def test_sv_size_filter():
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 15000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 0


def test_translocation_no_size_filter():
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr2", 10000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 1
    assert links[0].sv_type == "TRA"


def test_no_self_links():
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    links = find_links([c1], min_shared=2, min_sv_size=20000)
    assert len(links) == 0


def test_sv_type_assigned():
    c_r = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c_l = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    links = find_links([c_r, c_l], min_shared=2, min_sv_size=20000)
    assert links[0].sv_type == "DEL"
