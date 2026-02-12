from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Segment:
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
