from io import StringIO
from stlfrsv.models import Cluster, Link, SVEvent
from stlfrsv.vcf import write_vcf

def _make_event(eid, chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)
    return SVEvent(event_id=eid, links=[link], filter_status="PASS")

def test_vcf_header():
    buf = StringIO()
    write_vcf([], buf)
    output = buf.getvalue()
    assert output.startswith("##fileformat=VCFv4.2")
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" in output

def test_vcf_del_record():
    buf = StringIO()
    write_vcf([_make_event("S1", "chr1", 10000, "R", "chr1", 50000, "L")], buf)
    lines = [l for l in buf.getvalue().strip().split("\n") if not l.startswith("#")]
    assert len(lines) == 1
    fields = lines[0].split("\t")
    assert fields[0] == "chr1"
    assert fields[1] == "10000"
    assert "<DEL>" in fields[4]
    assert "SVTYPE=DEL" in fields[7]

def test_vcf_tra_record():
    buf = StringIO()
    write_vcf([_make_event("S2", "chr1", 10000, "R", "chr2", 50000, "L")], buf)
    lines = [l for l in buf.getvalue().strip().split("\n") if not l.startswith("#")]
    fields = lines[0].split("\t")
    assert "SVTYPE=BND" in fields[7]
    assert "CHR2=chr2" in fields[7]
