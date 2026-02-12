from stlfrsv.models import Segment, Cluster, Link
from stlfrsv.phase import split_by_haplotype

def _make_cluster(cid, chrom, pos, ori, barcodes):
    segs = [Segment(barcode=bc, chrom=chrom, start=pos, end=pos+100, read_count=5, seg_index=i) for i, bc in enumerate(barcodes)]
    return Cluster(cluster_id=cid, chrom=chrom, position=pos, orientation=ori, segments=segs)

def test_no_phase_data_passthrough():
    c1 = _make_cluster(0, "chr1", 1000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=3)
    result = split_by_haplotype([link], phase_data=None)
    assert len(result) == 1
    assert result[0].phase is None

def test_phase_assignment():
    c1 = _make_cluster(0, "chr1", 1000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=3)
    phase_data = {1: "H1", 2: "H1", 3: "H1", 4: "H2", 5: "H2", 6: "H2", 7: "H2"}
    result = split_by_haplotype([link], phase_data=phase_data)
    assert result[0].phase is not None
