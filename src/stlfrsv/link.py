"""Stage 3: Find cluster pairs sharing barcodes."""
from __future__ import annotations

import logging
from itertools import combinations

from stlfrsv.models import Cluster, Link

logger = logging.getLogger(__name__)


def find_links(
    clusters: list[Cluster],
    min_shared: int = 4,
    min_sv_size: int = 20_000,
) -> list[Link]:
    """Find cluster pairs sharing at least min_shared barcodes (Stage 3).

    Tests all cluster pairs. For same-chromosome pairs, also requires
    distance >= min_sv_size to avoid noise from normal barcode spread.
    Inter-chromosomal pairs skip the distance filter.
    """
    links: list[Link] = []

    for c1, c2 in combinations(clusters, 2):
        shared = c1.barcodes & c2.barcodes
        n_shared = len(shared)

        if n_shared < min_shared:
            continue

        if c1.chrom == c2.chrom:
            distance = abs(c1.position - c2.position)
            if distance < min_sv_size:
                continue

        link = Link(
            cluster_a=c1,
            cluster_b=c2,
            shared_barcodes=n_shared,
        )
        links.append(link)

    logger.info("Found %d links from %d clusters", len(links), len(clusters))
    return links
