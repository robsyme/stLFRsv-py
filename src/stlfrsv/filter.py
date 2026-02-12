"""Stage 6: Region and segment filtering."""
from __future__ import annotations
from stlfrsv.models import Link


def parse_bed(lines: list[str]) -> list[tuple[str, int, int]]:
    """Parse BED-format lines into (chrom, start, end) tuples.

    Skips blank lines and lines starting with '#'.
    """
    regions = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        regions.append((parts[0], int(parts[1]), int(parts[2])))
    return regions


def parse_bedpe(lines: list[str]) -> list[tuple[str, int, int, str, int, int]]:
    """Parse BEDPE-format lines into (chr1, s1, e1, chr2, s2, e2) tuples.

    Skips blank lines and lines starting with '#'.
    """
    regions = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        regions.append((parts[0], int(parts[1]), int(parts[2]), parts[3], int(parts[4]), int(parts[5])))
    return regions


def _in_region(chrom, pos, regions):
    return any(c == chrom and s <= pos <= e for c, s, e in regions)


def _in_control(chrom_a, pos_a, chrom_b, pos_b, control):
    return any(
        c1 == chrom_a and s1 <= pos_a <= e1 and c2 == chrom_b and s2 <= pos_b <= e2
        for c1, s1, e1, c2, s2, e2 in control
    )


def apply_filters(links, blacklist=None, control_list=None):
    """Apply blacklist and control-list filters to links (Stage 6).

    Sets link.filters['blacklist'] and link.filters['control'] to
    'PASS' or 'FAIL'. Links are returned in-place (not copied).
    """
    for link in links:
        ca, cb = link.cluster_a, link.cluster_b
        link.filters["blacklist"] = (
            "FAIL"
            if blacklist
            and (_in_region(ca.chrom, ca.position, blacklist) or _in_region(cb.chrom, cb.position, blacklist))
            else "PASS"
        )
        link.filters["control"] = (
            "FAIL"
            if control_list
            and _in_control(ca.chrom, ca.position, cb.chrom, cb.position, control_list)
            else "PASS"
        )
    return links
