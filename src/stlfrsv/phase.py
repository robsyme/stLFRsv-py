"""Stage 4: Optional haplotype splitting of links using phase data."""
from __future__ import annotations
from collections import Counter
from stlfrsv.models import Link


def split_by_haplotype(links: list[Link], phase_data: dict[int, str] | None) -> list[Link]:
    """Assign haplotype labels to links using barcode phase data (Stage 4).

    For each link, counts phased shared barcodes. Assigns the majority
    haplotype if >= 75% agree, otherwise 'mixed'. Without phase_data,
    all links pass through with phase=None.
    """
    if phase_data is None:
        return links
    for link in links:
        shared = link.cluster_a.barcodes & link.cluster_b.barcodes
        hap_counts: Counter[str] = Counter()
        for bc in shared:
            if bc in phase_data:
                hap_counts[phase_data[bc]] += 1
        if hap_counts:
            majority_hap, count = hap_counts.most_common(1)[0]
            total_phased = sum(hap_counts.values())
            link.phase = majority_hap if count / total_phased >= 0.75 else "mixed"
        else:
            link.phase = "unphased"
    return links
