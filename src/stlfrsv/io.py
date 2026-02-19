"""I/O helpers for BAM reading and barcode parsing."""
from __future__ import annotations

import logging
import os
import re

import pysam

from stlfrsv.segment import ReadPair

logger = logging.getLogger(__name__)

BARCODE_ZERO = 0


def encode_barcode(a: int, b: int, c: int) -> int:
    """Pack three 20-bit barcode components into a single 60-bit integer.

    The stLFR barcode format is A_B_C where each component is 0-1048575.
    This packs them as (a << 40) | (b << 20) | c for efficient comparison.
    """
    return (a << 40) | (b << 20) | c


def parse_barcode(read_name: str) -> int | None:
    """Extract and encode the stLFR barcode from a read name.

    Expects format 'readname#A_B_C'. Returns None for barcode 0_0_0
    (unassigned). Raises ValueError if '#' delimiter is missing.
    """
    parts = read_name.rsplit("#", 1)
    if len(parts) != 2:
        raise ValueError(f"Read name missing '#' delimiter: {read_name}")
    fields = parts[1].split("_")
    a, b, c = int(fields[0]), int(fields[1]), int(fields[2])
    if a == 0 and b == 0 and c == 0:
        return None
    return encode_barcode(a, b, c)


_HUMAN_CHROM = re.compile(r"^(?:chr)?[0-9]{1,2}$|^(?:chr)?[XYM]$")


def ensure_bam_index(bam_path: str) -> None:
    """Create a BAM index if one does not already exist.

    Checks for both ``<bam>.bai`` and ``<prefix>.bai`` naming conventions.
    If neither exists, creates the index with ``pysam.index()``.  Raises
    :class:`SystemExit` with a user-friendly message when indexing fails
    (e.g. the BAM is not coordinate-sorted).
    """
    index_path = bam_path + ".bai"
    alt_index = bam_path.removesuffix(".bam") + ".bai"

    if os.path.exists(index_path) or os.path.exists(alt_index):
        return

    logger.info("BAM index not found, creating: %s", index_path)
    try:
        pysam.index(bam_path)
    except pysam.SamtoolsError as exc:
        raise SystemExit(
            f"Error: Failed to index '{bam_path}'. "
            "Ensure the BAM file is coordinate-sorted (samtools sort)."
        ) from exc


def read_pairs_from_bam(
    bam_path: str,
    max_insert_size: int = 900,
    human_only: bool = False,
) -> list[ReadPair]:
    """Read proper pairs from BAM and convert to ReadPair objects.

    Filters applied (matching split_process in barcode-sort.cpp):
    - Must be mapped, mate mapped, not duplicate, read1 only
    - Same chromosome as mate
    - Insert size < 3 * max_insert_size
    - Barcode not 0_0_0
    - Optional: human chromosomes only
    """
    pairs: list[ReadPair] = []
    ensure_bam_index(bam_path)

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch():
            if read.is_unmapped or read.mate_is_unmapped:
                continue
            if read.is_duplicate or read.is_read2:
                continue
            if read.reference_id != read.next_reference_id:
                continue
            if abs(read.template_length) >= 3 * max_insert_size:
                continue

            if human_only:
                chrom = read.reference_name
                if not _HUMAN_CHROM.match(chrom):
                    continue

            barcode = parse_barcode(read.query_name)
            if barcode is None:
                continue

            mid_pos = (read.reference_start + 1 + read.next_reference_start + 1) // 2
            pairs.append(ReadPair(barcode=barcode, chrom=read.reference_name, mid_pos=mid_pos))

    logger.info("Read %d proper pairs from %s", len(pairs), bam_path)
    return pairs
