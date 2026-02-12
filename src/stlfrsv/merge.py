"""Stage 7: Merge nearby breakpoints into SV events."""
from __future__ import annotations
from stlfrsv.models import Link, SVEvent


def merge_links(links: list[Link], merge_distance: int, max_links: int = 4) -> list[SVEvent]:
    """Merge nearby links into SV events (Stage 7).

    Two links merge if both their A and B cluster positions are within
    merge_distance. Each event contains at most max_links links. Events
    receive sequential IDs ('S1', 'S2', ...).
    """
    if not links:
        return []
    assigned = [False] * len(links)
    events: list[SVEvent] = []
    event_counter = 0
    for i, link_i in enumerate(links):
        if assigned[i]:
            continue
        group = [link_i]
        assigned[i] = True
        for j in range(i + 1, len(links)):
            if assigned[j] or len(group) >= max_links:
                continue
            link_j = links[j]
            if (
                link_i.cluster_a.chrom == link_j.cluster_a.chrom
                and link_i.cluster_b.chrom == link_j.cluster_b.chrom
                and abs(link_i.cluster_a.position - link_j.cluster_a.position) <= merge_distance
                and abs(link_i.cluster_b.position - link_j.cluster_b.position) <= merge_distance
            ):
                group.append(link_j)
                assigned[j] = True
        event_counter += 1
        events.append(SVEvent(event_id=f"S{event_counter}", links=group))
    return events
