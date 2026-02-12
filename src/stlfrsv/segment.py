# src/stlfrsv/segment.py
"""Stage 1: BAM -> Segments via gap-based segmentation."""
from __future__ import annotations

from dataclasses import dataclass
from itertools import groupby

from stlfrsv.models import Segment


@dataclass(order=True)
class ReadPair:
    barcode: int
    chrom: str
    mid_pos: int


def segment_reads(
    reads: list[ReadPair],
    gap_size: int,
    min_barcode_reads: int,
    min_segment_reads: int,
) -> list[Segment]:
    """Group sorted read pairs into segments by barcode, chrom, and gap distance.

    Mirrors onebar_process() from barcode-sort.cpp.
    Reads must be sorted by (barcode, chrom, mid_pos).
    """
    reads.sort()
    segments: list[Segment] = []

    for barcode, barcode_reads in groupby(reads, key=lambda r: r.barcode):
        barcode_list = list(barcode_reads)
        if len(barcode_list) < min_barcode_reads:
            continue
        _segment_one_barcode(
            barcode, barcode_list, gap_size, min_barcode_reads, min_segment_reads, segments
        )

    return segments


def _segment_one_barcode(
    barcode: int,
    reads: list[ReadPair],
    gap_size: int,
    min_barcode_reads: int,
    min_segment_reads: int,
    out: list[Segment],
) -> None:
    """Process reads from a single barcode into segments."""
    seg_index = 0
    current_group: list[ReadPair] = []
    last_chrom: str | None = None
    last_pos: int = 0

    def flush_group() -> None:
        nonlocal seg_index
        if len(current_group) >= min_segment_reads and len(reads) >= min_barcode_reads:
            out.append(
                Segment(
                    barcode=barcode,
                    chrom=current_group[0].chrom,
                    start=current_group[0].mid_pos,
                    end=current_group[-1].mid_pos,
                    read_count=len(current_group),
                    seg_index=seg_index,
                )
            )
            seg_index += 1

    for read in reads:
        if read.chrom != last_chrom:
            # Chromosome change -> flush
            if current_group:
                flush_group()
                current_group = []
            current_group.append(read)
            last_chrom = read.chrom
            last_pos = read.mid_pos
        else:
            gap = read.mid_pos - last_pos
            if gap >= gap_size:
                # Gap too large -> flush and start new segment
                if current_group:
                    flush_group()
                    current_group = []
            last_pos = read.mid_pos
            current_group.append(read)

    if current_group:
        flush_group()
