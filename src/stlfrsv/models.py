"""Core data models for the stLFRsv pipeline.

All pipeline stages communicate through these four dataclasses:
Segment -> Cluster -> Link -> SVEvent.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Segment:
    """A contiguous run of reads from a single barcode on one chromosome.

    Produced by Stage 1 (segmentation). Each segment represents a genomic
    interval where a barcode has continuous read coverage, bounded by gaps
    exceeding the gap_size threshold or chromosome boundaries.
    """
    barcode: int
    chrom: str
    start: int
    end: int
    read_count: int
    seg_index: int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass
class Cluster:
    """A bin-aligned collection of segment endpoints at a genomic position.

    Produced by Stage 2 (clustering). Left (L) clusters collect segment start
    positions; right (R) clusters collect segment end positions. Each cluster
    is positioned at a multiple of bin_size.
    """

    cluster_id: int
    chrom: str
    position: int
    orientation: str  # "L" or "R"
    segments: list[Segment] = field(default_factory=list)

    @property
    def barcodes(self) -> set[int]:
        return {s.barcode for s in self.segments}

    @property
    def barcode_count(self) -> int:
        return len(self.barcodes)


@dataclass
class Link:
    """A pair of clusters sharing more barcodes than expected by chance.

    Produced by Stage 3 (linking). The SV type is inferred from cluster
    orientations: RL=DEL, LR=DUP, RR/LL=INV, different chromosomes=TRA.
    """

    cluster_a: Cluster
    cluster_b: Cluster
    shared_barcodes: int
    score: float = 0.0
    filters: dict = field(default_factory=dict)
    phase: str | None = None

    @property
    def sv_type(self) -> str:
        if self.cluster_a.chrom != self.cluster_b.chrom:
            return "TRA"
        ori = self.cluster_a.orientation + self.cluster_b.orientation
        match ori:
            case "RL":
                return "DEL"
            case "LR":
                return "DUP"
            case "RR" | "LL":
                return "INV"
            case _:
                return "UNK"


@dataclass
class SVEvent:
    """A structural variant call composed of one or more merged links.

    Produced by Stage 7 (merging). The primary_link (highest-scoring) determines
    the reported position, SV type, and quality score.
    """

    event_id: str
    links: list[Link] = field(default_factory=list)
    filter_status: str = "."

    @property
    def primary_link(self) -> Link:
        return max(self.links, key=lambda l: l.score)

    @property
    def sv_type(self) -> str:
        return self.primary_link.sv_type

    @property
    def chrom_a(self) -> str:
        return self.primary_link.cluster_a.chrom

    @property
    def pos_a(self) -> int:
        return self.primary_link.cluster_a.position

    @property
    def chrom_b(self) -> str:
        return self.primary_link.cluster_b.chrom

    @property
    def pos_b(self) -> int:
        return self.primary_link.cluster_b.position

    @property
    def quality(self) -> float:
        return self.primary_link.score
