from stlfrsv.models import Cluster, Link, SVEvent
from stlfrsv.merge import merge_links

def _make_link(chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    return Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)

def test_single_link_single_event():
    events = merge_links([_make_link("chr1", 10000, "R", "chr1", 50000, "L")], merge_distance=25000)
    assert len(events) == 1 and len(events[0].links) == 1

def test_nearby_links_merge():
    l1 = _make_link("chr1", 10000, "R", "chr1", 50000, "L", score=25.0)
    l2 = _make_link("chr1", 11000, "R", "chr1", 51000, "L", score=20.0)
    events = merge_links([l1, l2], merge_distance=25000)
    assert len(events) == 1 and len(events[0].links) == 2

def test_distant_links_separate():
    l1 = _make_link("chr1", 10000, "R", "chr1", 50000, "L")
    l2 = _make_link("chr1", 200000, "R", "chr1", 400000, "L")
    assert len(merge_links([l1, l2], merge_distance=25000)) == 2

def test_max_links_per_event():
    links = [_make_link("chr1", 10000+i*100, "R", "chr1", 50000+i*100, "L") for i in range(10)]
    for event in merge_links(links, merge_distance=25000, max_links=4):
        assert len(event.links) <= 4

def test_event_ids_sequential():
    events = merge_links([_make_link("chr1", 10000, "R", "chr1", 50000, "L"), _make_link("chr2", 10000, "R", "chr2", 50000, "L")], merge_distance=25000)
    assert events[0].event_id == "S1" and events[1].event_id == "S2"
