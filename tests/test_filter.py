from stlfrsv.models import Cluster, Link
from stlfrsv.filter import apply_filters, parse_bed, parse_bedpe

def _make_link(chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    return Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)

def test_no_filters_passthrough():
    link = _make_link("chr1", 1000, "R", "chr1", 50000, "L")
    result = apply_filters([link])
    assert result[0].filters.get("blacklist") == "PASS"
    assert result[0].filters.get("control") == "PASS"

def test_blacklist_filters():
    link = _make_link("chr1", 5000, "R", "chr1", 50000, "L")
    result = apply_filters([link], blacklist=[("chr1", 4000, 6000)])
    assert result[0].filters["blacklist"] == "FAIL"

def test_control_list_filters():
    link = _make_link("chr1", 5000, "R", "chr1", 50000, "L")
    result = apply_filters([link], control_list=[("chr1", 4000, 6000, "chr1", 49000, 51000)])
    assert result[0].filters["control"] == "FAIL"

def test_parse_bed():
    assert parse_bed(["chr1\t1000\t2000\n"]) == [("chr1", 1000, 2000)]

def test_parse_bedpe():
    assert parse_bedpe(["chr1\t1000\t2000\tchr2\t3000\t4000\n"]) == [("chr1", 1000, 2000, "chr2", 3000, 4000)]
