# stLFRsv Python Rewrite — Design Document

## Goal

Modernized Python reimplementation of [BGI-biotools/stLFRsv](https://github.com/BGI-biotools/stLFRsv), a structural variation detector for stLFR linked-read sequencing data. The original is written in Perl + C++ with R dependencies and is difficult to install. This rewrite targets `pip install stlfrsv`.

## Decisions

| Decision | Choice |
|----------|--------|
| Performance approach | Pure pysam + numpy (no compiled extensions) |
| Statistics | scipy + numpy (replaces R) |
| CLI framework | argparse (stdlib) |
| Python version | 3.10+ |
| Packaging | pyproject.toml with hatchling |
| Reference data | User-provided only (no bundled files) |
| Visualization | Skipped for v1 |
| Output format | VCF |

## Dependencies

Three runtime dependencies, all pip-installable:

- **pysam** — BAM reading
- **numpy** — numerical operations
- **scipy** — statistical functions (lognorm fit, wilcoxon, fisher_exact)

## Package Structure

```
stlfrsv-py/
├── pyproject.toml
├── src/
│   └── stlfrsv/
│       ├── __init__.py
│       ├── cli.py              # argparse entry point
│       ├── segment.py          # Stage 1: BAM → segments
│       ├── cluster.py          # Stage 2: segment end clustering
│       ├── link.py             # Stage 3: shared barcode linking
│       ├── phase.py            # Stage 4: haplotype splitting
│       ├── judge.py            # Stage 5: quality judgment
│       ├── filter.py           # Stage 6: region/segment filtering
│       ├── merge.py            # Stage 7: event consolidation
│       ├── vcf.py              # VCF output writing
│       ├── io.py               # Shared I/O (BAM reading, barcode parsing)
│       └── stats.py            # Statistical helpers (lognorm fit, tests)
└── tests/
    ├── conftest.py
    ├── test_segment.py
    ├── test_cluster.py
    └── ...
```

## Pipeline Flow

```
BAM file
  │
  ▼
1. segment.py  ─── Parse BAM, extract barcodes, group reads,
  │                 gap-based segmentation → Segment objects
  ▼
2. cluster.py  ─── Bin segment endpoints by position,
  │                 merge nearby bins → Cluster objects
  ▼
3. link.py     ─── Find cluster pairs sharing barcodes,
  │                 apply statistical thresholds → Link objects
  ▼
4. phase.py    ─── (Optional) Split links by haplotype
  │                 using phased variant data
  ▼
5. judge.py    ─── Validate each link: barcode distribution
  │                 symmetry, mapping quality, paired-end support,
  │                 Wilcoxon/Fisher tests → scored Links
  ▼
6. filter.py   ─── (Optional) Apply user-provided blacklist/
  │                 control list BED/BEDPE files
  ▼
7. merge.py    ─── Consolidate nearby breakpoints into SV
  │                 events, classify type (DEL/DUP/INV/TRA)
  ▼
  VCF output
```

Simplifications vs. original:
- Stages 2–4 in the original (sin-cluster, link-id, link-sin-seg) collapse into stages 2–3 since intermediate file shuffling was an artifact of Perl's architecture
- Auto-parameter detection stays (samples largest chromosome, fits log-normal to gap distribution)
- Barcode encoding stays as 60-bit integer (3x20 bits) for memory efficiency
- In-memory data flow between stages instead of intermediate binary/text files

## Data Structures

```python
@dataclass
class Segment:
    barcode: int          # 60-bit encoded barcode
    chrom: str
    start: int
    end: int
    read_count: int       # supporting read pairs
    seg_index: int        # index within barcode

@dataclass
class Cluster:
    cluster_id: int
    chrom: str
    position: int
    orientation: str      # 'L' (left/start) or 'R' (right/end)
    segments: list[Segment]

@dataclass
class Link:
    cluster_a: Cluster
    cluster_b: Cluster
    shared_barcodes: int
    sv_type: str          # DEL, DUP, INV, TRA
    score: float          # quality score from judge stage
    filters: dict         # heatmap, phase, mapq, etc.
    phase: str | None     # haplotype assignment

@dataclass
class SVEvent:
    event_id: str
    sv_type: str
    chrom_a: str
    pos_a: int
    chrom_b: str
    pos_b: int
    links: list[Link]     # constituent breakpoints (max 4)
    quality: float
    filter_status: str    # PASS or filter name
```

### Barcode Parsing

From read ID format `name#XXX_XXX_XXX`:

```python
def parse_barcode(read_name: str) -> int:
    parts = read_name.rsplit('#', 1)[1].split('_')
    return (int(parts[0]) << 40) | (int(parts[1]) << 20) | int(parts[2])
```

### SV Type Classification

From link orientations (same logic as original):
- R→L = Deletion
- L→R = Duplication
- L→L or R→R = Inversion
- Different chromosomes = Translocation

## CLI Interface

```
stlfrsv --bam input.bam --output results.vcf [options]

Required:
  --bam PATH              Sorted, indexed BAM with barcode-tagged read IDs
  --output PATH           Output VCF path

Auto-detected (override if needed):
  --gap-size INT          Max gap between reads in a segment (default: auto)
  --bin-size INT          Cluster bin size (default: auto)
  --merge-distance INT    Merge distance for nearby clusters (default: auto)

Filtering:
  --min-barcode-reads INT Minimum reads per barcode (default: 5)
  --min-segment-reads INT Minimum reads per segment (default: 2)
  --min-shared INT        Minimum shared barcodes for a link (default: 4)
  --min-sv-size INT       Minimum SV size in bp (default: 20000)
  --blacklist PATH        BED file of regions to exclude
  --control-list PATH     BEDPE file of known false positives

Optional:
  --phase-dir PATH        Directory of HapCUT2 phase files
  --threads INT           Number of threads (default: 4)
  --reference-name STR    Restrict to standard chromosomes (e.g. "human")
  --verbose               Increase logging output
```

~15 parameters vs. 53 in the original. The rest are either auto-detected or were artifacts of the multi-binary architecture.

## Auto-Parameter Detection

Same approach as the original:
1. Sample reads from the largest chromosome
2. Compute gap distances between consecutive reads within each barcode
3. Fit a log-normal distribution to gap sizes using `scipy.stats.lognorm.fit`
4. Derive thresholds from quantiles:
   - `gap_size` from the 99.5th percentile of the gap distribution
   - `bin_size` from the 95th percentile of segment sizes
   - `merge_distance` as 2x `bin_size`

## Statistical Methods (replacing R)

| Original (R) | Python replacement |
|---|---|
| `quantile()` | `numpy.quantile()` |
| `fitdistr(..., "lognormal")` | `scipy.stats.lognorm.fit()` |
| `qlnorm()` | `scipy.stats.lognorm.ppf()` |
| Wilcoxon rank-sum test | `scipy.stats.ranksums()` |
| Fisher's exact test | `scipy.stats.fisher_exact()` |
