"""Command-line interface for stLFRsv."""
from __future__ import annotations

import argparse
import logging
import sys

logger = logging.getLogger(__name__)


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the stlfrsv command.

    Parameters are organized into three groups: required (--bam, --output),
    auto-detected (--gap-size, --bin-size, --merge-distance), and optional
    filtering/tuning flags.
    """
    parser = argparse.ArgumentParser(
        prog="stlfrsv",
        description="Structural variation detection for stLFR linked-read data",
    )
    # Required
    parser.add_argument("--bam", required=True, help="Sorted, indexed BAM with barcode-tagged read IDs")
    parser.add_argument("--output", required=True, help="Output VCF path")

    # Auto-detected
    parser.add_argument("--gap-size", type=int, default=None, help="Max gap between reads in a segment (default: auto)")
    parser.add_argument("--bin-size", type=int, default=None, help="Cluster bin size (default: auto)")
    parser.add_argument("--merge-distance", type=int, default=None, help="Merge distance for nearby clusters (default: auto)")

    # Filtering
    parser.add_argument("--min-barcode-reads", type=int, default=8, help="Minimum reads per barcode (default: 8)")
    parser.add_argument("--min-segment-reads", type=int, default=4, help="Minimum reads per segment (default: 4)")
    parser.add_argument("--min-shared", type=int, default=4, help="Minimum shared barcodes for a link (default: 4)")
    parser.add_argument("--min-sv-size", type=int, default=20000, help="Minimum SV size in bp (default: 20000)")
    parser.add_argument("--blacklist", default=None, help="BED file of regions to exclude")
    parser.add_argument("--control-list", default=None, help="BEDPE file of known false positives")

    # Optional
    parser.add_argument("--phase-dir", default=None, help="Directory of HapCUT2 phase files")
    parser.add_argument("--threads", type=int, default=4, help="Number of threads (default: 4)")
    parser.add_argument("--human-only", action="store_true", help="Restrict to standard human chromosomes")
    parser.add_argument("--max-insert-size", type=int, default=300, help="Maximum insert size for read pairs (default: 300)")
    parser.add_argument("--verbose", action="store_true", help="Increase logging output")

    return parser


def main(argv: list[str] | None = None) -> None:
    """Run the full stLFRsv SV detection pipeline.

    Orchestrates all 7 stages: read BAM, segment, cluster, link, phase,
    judge, filter, merge, and write VCF. Parameters not provided on the
    command line are auto-detected from the gap-distance distribution.
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    from stlfrsv.io import read_pairs_from_bam
    from stlfrsv.segment import segment_reads
    from stlfrsv.stats import fit_gap_distribution, compute_auto_params
    from stlfrsv.cluster import cluster_segments
    from stlfrsv.link import find_links
    from stlfrsv.phase import split_by_haplotype
    from stlfrsv.filter import apply_filters, parse_bed, parse_bedpe
    from stlfrsv.merge import merge_links
    from stlfrsv.vcf import write_vcf

    import numpy as np

    # Stage 0: Read BAM
    logger.info("Reading BAM file: %s", args.bam)
    pairs = read_pairs_from_bam(
        args.bam,
        max_insert_size=args.max_insert_size,
        human_only=args.human_only,
    )

    if not pairs:
        logger.error("No valid read pairs found in BAM file")
        sys.exit(1)

    # Auto-parameter detection
    gap_size = args.gap_size
    bin_size = args.bin_size
    merge_dist = args.merge_distance

    if gap_size is None or bin_size is None or merge_dist is None:
        logger.info("Auto-detecting parameters from gap distribution...")
        gaps = []
        sorted_pairs = sorted(pairs)
        last_bc = None
        last_chrom = None
        last_pos = 0
        for p in sorted_pairs:
            if p.barcode == last_bc and p.chrom == last_chrom:
                gaps.append(p.mid_pos - last_pos)
            last_bc = p.barcode
            last_chrom = p.chrom
            last_pos = p.mid_pos

        gap_array = np.array(gaps)
        q65, q93, q98 = fit_gap_distribution(gap_array)
        auto = compute_auto_params(q65, q93, q98)
        gap_size = gap_size or auto.gap_size
        bin_size = bin_size or auto.bin_size
        merge_dist = merge_dist or (auto.merge_distance * bin_size)

    logger.info("Parameters: gap=%d, bin=%d, merge=%d", gap_size, bin_size, merge_dist)

    # Stage 1: Segment
    logger.info("Stage 1: Generating segments...")
    segments = segment_reads(pairs, gap_size, args.min_barcode_reads, args.min_segment_reads)
    logger.info("Generated %d segments", len(segments))

    if not segments:
        logger.error("No segments generated")
        sys.exit(1)

    # Stage 2: Cluster
    logger.info("Stage 2: Clustering segment endpoints...")
    clusters = cluster_segments(segments, bin_size)
    logger.info("Generated %d clusters", len(clusters))

    # Stage 3: Link
    logger.info("Stage 3: Finding shared barcode links...")
    links = find_links(clusters, min_shared=args.min_shared, min_sv_size=args.min_sv_size)
    logger.info("Found %d links", len(links))

    if not links:
        logger.warning("No SV links found")
        with open(args.output, "w") as f:
            write_vcf([], f)
        return

    # Stage 4: Phase (optional)
    logger.info("Stage 4: Phase splitting...")
    links = split_by_haplotype(links, phase_data=None)

    # Stage 5: Judge (simplified - score = shared_barcodes for now)
    logger.info("Stage 5: Quality judgment...")
    for link in links:
        link.score = float(link.shared_barcodes)
        link.filters["comprehensive"] = "PASS" if link.score >= 4 else "FAIL"

    # Stage 6: Filter
    logger.info("Stage 6: Filtering...")
    blacklist = None
    control_list = None
    if args.blacklist:
        with open(args.blacklist) as f:
            blacklist = parse_bed(f.readlines())
    if args.control_list:
        with open(args.control_list) as f:
            control_list = parse_bedpe(f.readlines())
    links = apply_filters(links, blacklist=blacklist, control_list=control_list)

    # Keep only passing links
    passing = [l for l in links if l.filters.get("blacklist") == "PASS" and l.filters.get("control") == "PASS"]
    logger.info("%d links pass filters", len(passing))

    # Stage 7: Merge
    logger.info("Stage 7: Merging into events...")
    events = merge_links(passing, merge_distance=merge_dist)
    logger.info("Generated %d SV events", len(events))

    # Write VCF
    logger.info("Writing VCF to %s", args.output)
    with open(args.output, "w") as f:
        write_vcf(events, f)

    logger.info("Done. %d SV events written.", len(events))
