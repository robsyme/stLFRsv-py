"""Stage 2: Bin segment endpoints into clusters."""
from __future__ import annotations

import math
from collections import defaultdict

from stlfrsv.models import Cluster, Segment


def cluster_segments(segments: list[Segment], bin_size: int) -> list[Cluster]:
    bins: dict[tuple[str, int, str], list[Segment]] = defaultdict(list)

    for seg in segments:
        pos_l = (math.floor(seg.start / bin_size) + 1) * bin_size
        pos_r = math.floor(seg.end / bin_size) * bin_size
        bins[(seg.chrom, pos_l, "L")].append(seg)
        bins[(seg.chrom, pos_r, "R")].append(seg)

    clusters: list[Cluster] = []
    for cluster_id, ((chrom, position, orientation), segs) in enumerate(sorted(bins.items())):
        clusters.append(
            Cluster(
                cluster_id=cluster_id,
                chrom=chrom,
                position=position,
                orientation=orientation,
                segments=list(segs),
            )
        )

    return clusters
