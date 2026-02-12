# stLFRsv

Structural variation detection for stLFR linked-read sequencing data.

A Python reimplementation of [BGI-biotools/stLFRsv](https://github.com/BGI-biotools/stLFRsv), designed to be pip-installable with minimal dependencies.

## Installation

Using [uv](https://docs.astral.sh/uv/) (recommended):

```bash
uv tool install git+https://github.com/robsyme/stLFRsv-py
```

Or run directly without installing:

```bash
uvx --from git+https://github.com/robsyme/stLFRsv-py stlfrsv --bam sample.bam --output calls.vcf
```

From a local clone:

```bash
uv tool install .
```

Using pip:

```bash
pip install git+https://github.com/robsyme/stLFRsv-py
# or from a local clone
pip install .
```

For development:

```bash
uv sync --dev
# or
pip install -e ".[dev]"
```

**Requirements:** Python 3.10+, pysam, numpy, scipy.

## Quick Start

```bash
stlfrsv --bam sample.bam --output calls.vcf
```

The input BAM must be coordinate-sorted, indexed, and have stLFR barcodes in read names (format: `readname#A_B_C`).

## How It Works

stLFRsv detects structural variants by analyzing barcode sharing patterns across genomic positions. The pipeline has 7 stages:

1. **Segment** -- Group reads by barcode into contiguous segments, splitting on large gaps
2. **Cluster** -- Bin segment endpoints into position clusters
3. **Link** -- Find cluster pairs sharing more barcodes than expected by chance
4. **Phase** -- (Optional) Split links by haplotype using external phasing data
5. **Judge** -- Score each link using statistical tests on barcode contact matrices
6. **Filter** -- Remove links in blacklisted regions or matching known false positives
7. **Merge** -- Consolidate nearby links into SV events and write VCF

Key parameters (gap size, bin size, merge distance) are auto-detected from the data unless overridden.

## CLI Reference

```
stlfrsv --bam BAM --output VCF [options]
```

### Required

| Flag | Description |
|------|-------------|
| `--bam BAM` | Coordinate-sorted, indexed BAM with barcode-tagged read names |
| `--output VCF` | Output VCF file path |

### Auto-Detected Parameters

These are computed from the insert-size distribution unless explicitly set:

| Flag | Default | Description |
|------|---------|-------------|
| `--gap-size INT` | auto | Maximum gap (bp) between reads within a segment |
| `--bin-size INT` | auto | Bin size (bp) for clustering segment endpoints |
| `--merge-distance INT` | auto | Maximum distance (bp) to merge nearby SV breakpoints |

### Filtering

| Flag | Default | Description |
|------|---------|-------------|
| `--min-barcode-reads INT` | 8 | Minimum reads per barcode (barcodes below this are discarded) |
| `--min-segment-reads INT` | 4 | Minimum reads per segment (segments below this are discarded) |
| `--min-shared INT` | 4 | Minimum shared barcodes between clusters to form a link |
| `--min-sv-size INT` | 20000 | Minimum SV size in bp (intra-chromosomal links closer than this are discarded) |
| `--blacklist BED` | none | BED file of regions to exclude (e.g. centromeres, segmental duplications) |
| `--control-list BEDPE` | none | BEDPE file of known false-positive breakpoint pairs |

### Other Options

| Flag | Default | Description |
|------|---------|-------------|
| `--max-insert-size INT` | 300 | Expected insert size; reads with insert > 3x this are discarded |
| `--human-only` | off | Restrict analysis to standard human chromosomes (chr1-22, X, Y, M) |
| `--verbose` | off | Enable debug logging |

## Output Format

Output is VCF 4.2 with the following INFO fields:

| Field | Description |
|-------|-------------|
| `SVTYPE` | SV type: `DEL`, `DUP`, `INV`, or `BND` (translocation) |
| `END` | End position (intra-chromosomal SVs) |
| `SVLEN` | SV length (negative for deletions) |
| `CHR2` | Mate chromosome (translocations only) |
| `POS2` | Mate position (translocations only) |
| `SHARED_BC` | Number of shared barcodes supporting the call |
| `NLINKS` | Number of supporting links merged into this event |

## Barcode Format

stLFR barcodes are encoded in read names as `readname#A_B_C` where A, B, C are integers (each 0-1048575). Reads with barcode `0_0_0` are treated as unassigned and excluded.

## Differences from the Original

This Python version differs from the original Perl/C++ implementation:

- **No R dependency** -- Statistical tests use scipy/numpy instead of R
- **In-memory pipeline** -- No intermediate files between stages
- **Auto-detection only** -- Parameters are auto-detected (manual mode parameters like `bin`, `gap`, `merge1` can be overridden via CLI flags)
- **Simplified judge stage** -- Currently uses shared barcode count as quality score (full heatmap scoring is implemented but not yet wired into the CLI pipeline)
- **VCF output only** -- The original produces many intermediate file formats; this version outputs VCF directly

## License

MIT
