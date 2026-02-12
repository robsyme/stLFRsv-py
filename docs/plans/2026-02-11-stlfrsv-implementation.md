# stLFRsv Python Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Implement a pip-installable Python SV caller for stLFR linked-read data, porting the core algorithms from BGI-biotools/stLFRsv.

**Architecture:** A 7-stage pipeline (segment → cluster → link → phase → judge → filter → merge → VCF) using in-memory data flow between stages. All data structures are Python dataclasses. BAM access via pysam, statistics via scipy/numpy.

**Tech Stack:** Python 3.10+, pysam, numpy, scipy, hatchling (build), pytest (test)

**Reference implementation:** `/Users/robsyme/dev/github.com/BGI-biotools/stLFRsv/` (Perl + C++)

---

### Task 1: Project Scaffolding

**Files:**
- Create: `pyproject.toml`
- Create: `src/stlfrsv/__init__.py`
- Create: `.gitignore`

**Step 1: Create pyproject.toml**

```toml
[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"

[project]
name = "stlfrsv"
version = "0.1.0"
description = "Structural variation detection for stLFR linked-read sequencing data"
requires-python = ">=3.10"
dependencies = [
    "pysam>=0.22",
    "numpy>=1.24",
    "scipy>=1.10",
]

[project.scripts]
stlfrsv = "stlfrsv.cli:main"

[project.optional-dependencies]
dev = [
    "pytest>=7.0",
]
```

**Step 2: Create src/stlfrsv/__init__.py**

```python
"""stLFRsv: Structural variation detection for stLFR linked-read data."""
```

**Step 3: Create .gitignore**

Standard Python .gitignore (*.pyc, __pycache__, *.egg-info, dist/, .venv/, etc.)

**Step 4: Install in dev mode and verify**

Run: `pip install -e ".[dev]"`
Expected: Installs successfully

**Step 5: Commit**

```bash
git add pyproject.toml src/stlfrsv/__init__.py .gitignore
git commit -m "scaffold: project structure with pyproject.toml"
```

---

### Task 2: Data Models

**Files:**
- Create: `src/stlfrsv/models.py`
- Create: `tests/test_models.py`

**Step 1: Write failing tests for data models**

```python
# tests/test_models.py
from stlfrsv.models import Segment, Cluster, Link, SVEvent


def test_segment_creation():
    seg = Segment(barcode=123, chrom="chr1", start=1000, end=2000, read_count=10, seg_index=0)
    assert seg.barcode == 123
    assert seg.chrom == "chr1"
    assert seg.length == 1000


def test_cluster_creation():
    seg = Segment(barcode=1, chrom="chr1", start=100, end=200, read_count=5, seg_index=0)
    cluster = Cluster(cluster_id=0, chrom="chr1", position=100, orientation="L", segments=[seg])
    assert cluster.cluster_id == 0
    assert len(cluster.segments) == 1
    assert cluster.barcode_count == 1


def test_cluster_barcodes():
    s1 = Segment(barcode=1, chrom="chr1", start=100, end=200, read_count=5, seg_index=0)
    s2 = Segment(barcode=2, chrom="chr1", start=150, end=250, read_count=3, seg_index=0)
    s3 = Segment(barcode=1, chrom="chr1", start=300, end=400, read_count=4, seg_index=1)
    cluster = Cluster(cluster_id=0, chrom="chr1", position=100, orientation="L", segments=[s1, s2, s3])
    assert cluster.barcodes == {1, 2}
    assert cluster.barcode_count == 2


def test_link_sv_type_del():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "DEL"


def test_link_sv_type_dup():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="L", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="R", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "DUP"


def test_link_sv_type_inv():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="R", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "INV"


def test_link_sv_type_tra():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr2", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10)
    assert link.sv_type == "TRA"


def test_sv_event_creation():
    c1 = Cluster(cluster_id=0, chrom="chr1", position=1000, orientation="R", segments=[])
    c2 = Cluster(cluster_id=1, chrom="chr1", position=50000, orientation="L", segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=10, score=25.0)
    event = SVEvent(event_id="S1", links=[link])
    assert event.sv_type == "DEL"
    assert event.chrom_a == "chr1"
    assert event.pos_a == 1000
    assert event.chrom_b == "chr1"
    assert event.pos_b == 50000
    assert event.quality == 25.0
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_models.py -v`
Expected: FAIL (no module)

**Step 3: Implement models**

```python
# src/stlfrsv/models.py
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
```

**Step 4: Run tests**

Run: `pytest tests/test_models.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/models.py tests/test_models.py
git commit -m "feat: add core data models (Segment, Cluster, Link, SVEvent)"
```

---

### Task 3: Barcode Parsing and I/O Helpers

**Files:**
- Create: `src/stlfrsv/io.py`
- Create: `tests/test_io.py`

**Step 1: Write failing tests**

```python
# tests/test_io.py
import pytest
from stlfrsv.io import parse_barcode, encode_barcode, BARCODE_ZERO


def test_parse_barcode_standard():
    assert parse_barcode("readname#100_200_300") == encode_barcode(100, 200, 300)


def test_parse_barcode_encoding():
    bc = encode_barcode(100, 200, 300)
    assert bc == (100 << 40) | (200 << 20) | 300


def test_parse_barcode_zero_returns_none():
    """Barcode 0_0_0 means unassigned, should return None."""
    assert parse_barcode("readname#0_0_0") is None


def test_parse_barcode_no_hash_raises():
    with pytest.raises(ValueError):
        parse_barcode("readname_without_hash")


def test_barcode_zero_constant():
    assert BARCODE_ZERO == 0


def test_parse_barcode_large_values():
    bc = encode_barcode(1048575, 1048575, 1048575)  # max 20-bit value
    assert bc == (1048575 << 40) | (1048575 << 20) | 1048575
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_io.py -v`
Expected: FAIL

**Step 3: Implement io.py**

```python
# src/stlfrsv/io.py
"""I/O helpers for BAM reading and barcode parsing."""
from __future__ import annotations

BARCODE_ZERO = 0


def encode_barcode(a: int, b: int, c: int) -> int:
    return (a << 40) | (b << 20) | c


def parse_barcode(read_name: str) -> int | None:
    parts = read_name.rsplit("#", 1)
    if len(parts) != 2:
        raise ValueError(f"Read name missing '#' delimiter: {read_name}")
    fields = parts[1].split("_")
    a, b, c = int(fields[0]), int(fields[1]), int(fields[2])
    if a == 0 and b == 0 and c == 0:
        return None
    return encode_barcode(a, b, c)
```

**Step 4: Run tests**

Run: `pytest tests/test_io.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/io.py tests/test_io.py
git commit -m "feat: add barcode parsing and encoding"
```

---

### Task 4: Statistics Helpers

**Files:**
- Create: `src/stlfrsv/stats.py`
- Create: `tests/test_stats.py`

**Step 1: Write failing tests**

```python
# tests/test_stats.py
import numpy as np
from stlfrsv.stats import fit_gap_distribution, compute_auto_params


def test_fit_gap_distribution():
    """Given gap distances, fit lognormal and return quantiles."""
    rng = np.random.default_rng(42)
    # Simulate gap distances from a lognormal(8, 1) ≈ median ~3000
    gaps = rng.lognormal(mean=8.0, sigma=1.0, size=10000).astype(int)
    q65, q93, q98 = fit_gap_distribution(gaps, read_len=100, max_len=400000)
    # Quantiles should be reasonable (not exact due to randomness, but bounded)
    assert 100 < q65 < 400000
    assert q65 < q93 < q98


def test_compute_auto_params():
    """Auto params: bin from q65, merge from q65/q93, gap from q98."""
    params = compute_auto_params(q65=5000.0, q93=15000.0, q98=30000.0)
    assert params.bin_size == 5000  # round to nearest 100
    assert params.merge_distance == 3  # int(q93/q65 + 0.5)
    assert params.gap_size == 30000  # round to nearest 100


def test_compute_auto_params_rounding():
    params = compute_auto_params(q65=5432.0, q93=14567.0, q98=29876.0)
    assert params.bin_size == 5400  # int(5432/100+0.5)*100
    assert params.merge_distance == 3  # int(14567/5432+0.5)
    assert params.gap_size == 29900  # int(29876/100+0.5)*100
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_stats.py -v`
Expected: FAIL

**Step 3: Implement stats.py**

```python
# src/stlfrsv/stats.py
"""Statistical helpers replacing R calls in the original pipeline."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class AutoParams:
    bin_size: int
    merge_distance: int
    gap_size: int


def fit_gap_distribution(
    gaps: np.ndarray,
    read_len: int = 100,
    max_len: int = 400_000,
) -> tuple[float, float, float]:
    """Compute quantiles from gap distances (replaces R quantile calls).

    Filters gaps to [read_len, max_len], then returns 65th, 93rd, 98th percentiles.
    """
    filtered = gaps[(gaps > read_len) & (gaps < max_len)]
    q65 = float(np.quantile(filtered, 0.65))
    q93 = float(np.quantile(filtered, 0.93))
    q98 = float(np.quantile(filtered, 0.98))
    return q65, q93, q98


def compute_auto_params(q65: float, q93: float, q98: float) -> AutoParams:
    """Derive bin_size, merge_distance, gap_size from quantiles.

    Mirrors the R-based auto-detection in LFR-sv.pl lines 249-251.
    """
    bin_size = int(q65 / 100 + 0.5) * 100
    merge_distance = int(q93 / q65 + 0.5)
    gap_size = int(q98 / 100 + 0.5) * 100
    return AutoParams(bin_size=bin_size, merge_distance=merge_distance, gap_size=gap_size)
```

**Step 4: Run tests**

Run: `pytest tests/test_stats.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/stats.py tests/test_stats.py
git commit -m "feat: add statistical helpers for auto-parameter detection"
```

---

### Task 5: Segment Generation (Stage 1)

This is the core of `barcode-sort.cpp` — the most critical stage. It reads BAM, groups reads by barcode, and splits into segments by gap size.

**Files:**
- Create: `src/stlfrsv/segment.py`
- Create: `tests/test_segment.py`

**Step 1: Write failing tests for the segmentation algorithm**

The segmentation logic can be tested without BAM files by providing pre-sorted read pairs.

```python
# tests/test_segment.py
from stlfrsv.segment import segment_reads, ReadPair
from stlfrsv.models import Segment


def test_single_barcode_single_segment():
    """All reads from one barcode on one chrom, no large gaps → one segment."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=300),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 1
    assert segments[0].barcode == 1
    assert segments[0].start == 100
    assert segments[0].end == 300
    assert segments[0].read_count == 3


def test_single_barcode_gap_splits():
    """Large gap splits barcode into two segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].end == 200
    assert segments[1].start == 10000


def test_different_chroms_split():
    """Reads on different chromosomes form separate segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr2", mid_pos=100),
        ReadPair(barcode=1, chrom="chr2", mid_pos=200),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].chrom == "chr1"
    assert segments[1].chrom == "chr2"


def test_min_barcode_reads_filter():
    """Barcode with too few reads is excluded entirely."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=5, min_segment_reads=1)
    assert len(segments) == 0


def test_min_segment_reads_filter():
    """Segment with too few reads after gap split is excluded."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=300),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),  # alone after gap
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 1  # only the first group passes


def test_multiple_barcodes():
    """Multiple barcodes each produce independent segments."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=2, chrom="chr1", mid_pos=500),
        ReadPair(barcode=2, chrom="chr1", mid_pos=600),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert len(segments) == 2
    assert segments[0].barcode == 1
    assert segments[1].barcode == 2


def test_seg_index_increments():
    """Segments within a barcode get sequential indices."""
    reads = [
        ReadPair(barcode=1, chrom="chr1", mid_pos=100),
        ReadPair(barcode=1, chrom="chr1", mid_pos=200),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10000),
        ReadPair(barcode=1, chrom="chr1", mid_pos=10100),
    ]
    segments = segment_reads(reads, gap_size=500, min_barcode_reads=2, min_segment_reads=2)
    assert segments[0].seg_index == 0
    assert segments[1].seg_index == 1
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_segment.py -v`
Expected: FAIL

**Step 3: Implement segment.py**

```python
# src/stlfrsv/segment.py
"""Stage 1: BAM → Segments via gap-based segmentation."""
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
            # Chromosome change → flush
            if current_group:
                flush_group()
                current_group = []
            current_group.append(read)
            last_chrom = read.chrom
            last_pos = read.mid_pos
        else:
            gap = read.mid_pos - last_pos
            if gap >= gap_size:
                # Gap too large → flush and start new segment
                if current_group:
                    flush_group()
                    current_group = []
            last_pos = read.mid_pos
            current_group.append(read)

    if current_group:
        flush_group()
```

**Step 4: Run tests**

Run: `pytest tests/test_segment.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/segment.py tests/test_segment.py
git commit -m "feat: add segment generation (Stage 1 - gap-based segmentation)"
```

---

### Task 6: BAM Reading into ReadPairs

**Files:**
- Modify: `src/stlfrsv/io.py`
- Create: `tests/test_bam_reading.py`
- Create: `tests/data/` (test fixtures)

This task adds the function that reads a BAM file and produces sorted ReadPair objects, filtering for proper pairs on the same chromosome with reasonable insert size. This mirrors the `split_process()` function from barcode-sort.cpp.

**Step 1: Write failing test**

```python
# tests/test_bam_reading.py
"""Tests for BAM → ReadPair conversion.

Uses pysam to create a minimal in-memory BAM for testing.
"""
import pysam
import pytest
from pathlib import Path
from stlfrsv.io import read_pairs_from_bam
from stlfrsv.segment import ReadPair


@pytest.fixture
def mini_bam(tmp_path: Path) -> Path:
    """Create a minimal BAM file with barcode-tagged reads."""
    bam_path = tmp_path / "test.bam"
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 1000000},
            {"SN": "chr2", "LN": 500000},
        ],
    })
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as outf:
        # Proper pair on chr1 barcode 1_2_3
        a = pysam.AlignedSegment(header)
        a.query_name = "read1#1_2_3"
        a.reference_id = 0
        a.reference_start = 100
        a.next_reference_id = 0
        a.next_reference_start = 200
        a.template_length = 200
        a.mapping_quality = 60
        a.query_sequence = "A" * 100
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.flag = 0x1 | 0x2 | 0x40  # paired, proper pair, read1
        outf.write(a)

        # Proper pair on chr1 barcode 1_2_3 (different position)
        b = pysam.AlignedSegment(header)
        b.query_name = "read2#1_2_3"
        b.reference_id = 0
        b.reference_start = 300
        b.next_reference_id = 0
        b.next_reference_start = 400
        b.template_length = 200
        b.mapping_quality = 60
        b.query_sequence = "A" * 100
        b.query_qualities = pysam.qualitystring_to_array("I" * 100)
        b.flag = 0x1 | 0x2 | 0x40
        outf.write(b)

        # Read with barcode 0_0_0 (should be skipped)
        c = pysam.AlignedSegment(header)
        c.query_name = "read3#0_0_0"
        c.reference_id = 0
        c.reference_start = 500
        c.next_reference_id = 0
        c.next_reference_start = 600
        c.template_length = 200
        c.mapping_quality = 60
        c.query_sequence = "A" * 100
        c.query_qualities = pysam.qualitystring_to_array("I" * 100)
        c.flag = 0x1 | 0x2 | 0x40
        outf.write(c)

    pysam.sort("-o", str(bam_path), str(bam_path))
    pysam.index(str(bam_path))
    return bam_path


def test_read_pairs_from_bam(mini_bam: Path):
    pairs = read_pairs_from_bam(str(mini_bam), max_insert_size=900)
    assert len(pairs) == 2
    assert all(isinstance(p, ReadPair) for p in pairs)
    assert pairs[0].barcode == pairs[1].barcode


def test_read_pairs_skip_zero_barcode(mini_bam: Path):
    pairs = read_pairs_from_bam(str(mini_bam), max_insert_size=900)
    # 0_0_0 barcode should be filtered out
    assert len(pairs) == 2
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_bam_reading.py -v`
Expected: FAIL

**Step 3: Add read_pairs_from_bam to io.py**

```python
# Add to src/stlfrsv/io.py
import logging
from pathlib import Path

import pysam

from stlfrsv.segment import ReadPair

logger = logging.getLogger(__name__)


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
    human_pattern = re.compile(r"^(?:chr)?[0-9]{1,2}$|^(?:chr)?[XYM]$")
    pairs: list[ReadPair] = []

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch():
            # Filters matching C++ flags: unmapped, mate unmapped, duplicate, read2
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
                if not human_pattern.match(chrom):
                    continue

            barcode = parse_barcode(read.query_name)
            if barcode is None:
                continue

            mid_pos = (read.reference_start + 1 + read.next_reference_start + 1) // 2
            pairs.append(ReadPair(barcode=barcode, chrom=read.reference_name, mid_pos=mid_pos))

    logger.info("Read %d proper pairs from %s", len(pairs), bam_path)
    return pairs
```

Also add `import re` at the top of io.py.

**Step 4: Run tests**

Run: `pytest tests/test_bam_reading.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/io.py tests/test_bam_reading.py
git commit -m "feat: add BAM reading with barcode extraction"
```

---

### Task 7: Clustering (Stage 2)

**Files:**
- Create: `src/stlfrsv/cluster.py`
- Create: `tests/test_cluster.py`

This mirrors `sin-cluster.pl`: bin segment endpoints by position, create clusters.

**Step 1: Write failing tests**

```python
# tests/test_cluster.py
from stlfrsv.models import Segment, Cluster
from stlfrsv.cluster import cluster_segments


def test_basic_clustering():
    """Segments at similar positions cluster together."""
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=1100, end=5900, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    # Both segment starts fall in same bin → one L cluster
    # Both segment ends fall in same bin → one R cluster
    l_clusters = [c for c in clusters if c.orientation == "L"]
    r_clusters = [c for c in clusters if c.orientation == "R"]
    assert len(l_clusters) >= 1
    assert len(r_clusters) >= 1


def test_different_chroms_separate():
    """Segments on different chromosomes produce separate clusters."""
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr2", start=1000, end=6000, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    chroms = {c.chrom for c in clusters}
    assert chroms == {"chr1", "chr2"}


def test_distant_segments_separate_clusters():
    """Segments far apart produce different clusters."""
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=2000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=100000, end=110000, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    l_clusters = [c for c in clusters if c.orientation == "L"]
    assert len(l_clusters) == 2


def test_cluster_position_is_bin_aligned():
    """Cluster position should be bin-aligned."""
    segs = [
        Segment(barcode=1, chrom="chr1", start=3456, end=8765, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    for c in clusters:
        assert c.position % 5000 == 0


def test_cluster_segments_attached():
    """Clusters should reference the segments that contribute to them."""
    segs = [
        Segment(barcode=1, chrom="chr1", start=1000, end=6000, read_count=5, seg_index=0),
        Segment(barcode=2, chrom="chr1", start=1100, end=6100, read_count=5, seg_index=0),
    ]
    clusters = cluster_segments(segs, bin_size=5000)
    l_clusters = [c for c in clusters if c.orientation == "L"]
    # Both segments should appear in the L cluster
    assert any(len(c.segments) == 2 for c in l_clusters)
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_cluster.py -v`
Expected: FAIL

**Step 3: Implement cluster.py**

```python
# src/stlfrsv/cluster.py
"""Stage 2: Bin segment endpoints into clusters."""
from __future__ import annotations

import math
from collections import defaultdict

from stlfrsv.models import Cluster, Segment


def cluster_segments(segments: list[Segment], bin_size: int) -> list[Cluster]:
    """Bin segment start/end positions into clusters.

    For each segment:
    - Left endpoint (L): bin = (floor(start / bin_size) + 1) * bin_size
    - Right endpoint (R): bin = floor(end / bin_size) * bin_size

    Mirrors sin-cluster.pl binning logic.
    """
    # Key: (chrom, position, orientation) → list of segments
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
```

**Step 4: Run tests**

Run: `pytest tests/test_cluster.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/cluster.py tests/test_cluster.py
git commit -m "feat: add segment endpoint clustering (Stage 2)"
```

---

### Task 8: Shared Barcode Linking (Stage 3)

**Files:**
- Create: `src/stlfrsv/link.py`
- Create: `tests/test_link.py`

This mirrors `link-id.pl`: find cluster pairs sharing barcodes, apply thresholds.

**Step 1: Write failing tests**

```python
# tests/test_link.py
from stlfrsv.models import Segment, Cluster, Link
from stlfrsv.link import find_links


def _make_cluster(cid, chrom, pos, ori, barcodes):
    """Helper: create cluster with segments from given barcodes."""
    segs = [
        Segment(barcode=bc, chrom=chrom, start=pos - 100, end=pos + 100, read_count=5, seg_index=i)
        for i, bc in enumerate(barcodes)
    ]
    return Cluster(cluster_id=cid, chrom=chrom, position=pos, orientation=ori, segments=segs)


def test_shared_barcodes_detected():
    """Two clusters sharing barcodes produce a link."""
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 1
    assert links[0].shared_barcodes == 3  # barcodes 3, 4, 5


def test_below_min_shared_filtered():
    """Links with too few shared barcodes are excluded."""
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5])
    links = find_links([c1, c2], min_shared=5, min_sv_size=20000)
    assert len(links) == 0


def test_sv_size_filter():
    """Links too close together (below min_sv_size) are excluded."""
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 15000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 0


def test_translocation_no_size_filter():
    """Translocations (different chroms) skip the size filter."""
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr2", 10000, "L", [3, 4, 5, 6, 7])
    links = find_links([c1, c2], min_shared=2, min_sv_size=20000)
    assert len(links) == 1
    assert links[0].sv_type == "TRA"


def test_no_self_links():
    """A cluster should not link to itself."""
    c1 = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    links = find_links([c1], min_shared=2, min_sv_size=20000)
    assert len(links) == 0


def test_sv_type_assigned():
    """Links get correct SV type based on orientations."""
    c_r = _make_cluster(0, "chr1", 10000, "R", [1, 2, 3, 4, 5])
    c_l = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    links = find_links([c_r, c_l], min_shared=2, min_sv_size=20000)
    assert links[0].sv_type == "DEL"
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_link.py -v`
Expected: FAIL

**Step 3: Implement link.py**

```python
# src/stlfrsv/link.py
"""Stage 3: Find cluster pairs sharing barcodes."""
from __future__ import annotations

import logging
from itertools import combinations

from stlfrsv.models import Cluster, Link

logger = logging.getLogger(__name__)


def find_links(
    clusters: list[Cluster],
    min_shared: int = 4,
    min_sv_size: int = 20_000,
) -> list[Link]:
    """Find all cluster pairs sharing at least min_shared barcodes.

    Mirrors link-id.pl shared barcode counting and filtering.
    """
    links: list[Link] = []

    for c1, c2 in combinations(clusters, 2):
        shared = c1.barcodes & c2.barcodes
        n_shared = len(shared)

        if n_shared < min_shared:
            continue

        # Size filter (intra-chromosomal only)
        if c1.chrom == c2.chrom:
            distance = abs(c1.position - c2.position)
            if distance < min_sv_size:
                continue

        link = Link(
            cluster_a=c1,
            cluster_b=c2,
            shared_barcodes=n_shared,
        )
        links.append(link)

    logger.info("Found %d links from %d clusters", len(links), len(clusters))
    return links
```

**Step 4: Run tests**

Run: `pytest tests/test_link.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/link.py tests/test_link.py
git commit -m "feat: add shared barcode linking (Stage 3)"
```

---

### Task 9: Segment Frequency Table

**Files:**
- Modify: `src/stlfrsv/stats.py`
- Create: `tests/test_seg_freq.py`

The frequency table is used by link-id.pl to determine expected barcode overlap at a given genomic distance. It's computed from segment sizes (see `process_bar` in LFR-sv.pl lines 533-563).

**Step 1: Write failing tests**

```python
# tests/test_seg_freq.py
from stlfrsv.stats import compute_segment_frequency


def test_basic_frequency():
    """Frequency table maps distance → expected shared barcode fraction."""
    # Two barcodes, each with one segment of length 10000
    segment_lengths_per_barcode = [[10000], [10000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert 5000 in freq
    assert freq[5000] > 0  # at distance 5000, segments of length 10000 still overlap
    assert freq[5000] <= 1.0


def test_frequency_decreases_with_distance():
    """Larger distances should have lower frequency."""
    segment_lengths_per_barcode = [[20000], [20000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert freq[5000] > freq[15000]


def test_frequency_zero_beyond_segments():
    """At distances larger than all segments, frequency should be zero."""
    segment_lengths_per_barcode = [[5000], [5000]]
    freq = compute_segment_frequency(segment_lengths_per_barcode, bin_size=5000, max_len=400000)
    assert freq.get(10000, 0) == 0
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_seg_freq.py -v`
Expected: FAIL

**Step 3: Add compute_segment_frequency to stats.py**

```python
# Add to src/stlfrsv/stats.py

def compute_segment_frequency(
    segment_lengths_per_barcode: list[list[int]],
    bin_size: int,
    max_len: int = 400_000,
    bin_ratio: float = 0.65,
) -> dict[int, float]:
    """Compute segment frequency table: distance → expected barcode overlap probability.

    For each barcode, computes the fraction of total segment length that extends
    beyond each distance threshold. Averages across barcodes. Scaled by bin_ratio.

    Mirrors process_bar() in LFR-sv.pl lines 533-563.
    """
    accum: dict[int, list[float, int]] = {}

    for seg_lengths in segment_lengths_per_barcode:
        sorted_lens = sorted(seg_lengths)
        total_len = sum(sorted_lens)
        if total_len == 0:
            continue

        for dist in range(bin_size, max_len + 1, bin_size):
            excess = sum(max(0, l - dist) for l in sorted_lens)
            ratio = excess / total_len

            if dist not in accum:
                accum[dist] = [0.0, 0]
            accum[dist][0] += ratio
            accum[dist][1] += 1

    freq: dict[int, float] = {}
    for dist, (total_ratio, count) in sorted(accum.items()):
        freq[dist] = (total_ratio / count) * bin_ratio

    return freq
```

**Step 4: Run tests**

Run: `pytest tests/test_seg_freq.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/stats.py tests/test_seg_freq.py
git commit -m "feat: add segment frequency table computation"
```

---

### Task 10: Quality Judgment (Stage 5)

**Files:**
- Create: `src/stlfrsv/judge.py`
- Create: `tests/test_judge.py`

This is the most complex stage. The key scoring logic from judge-link.pl uses heatmap analysis of barcode distributions around breakpoints. We implement a simplified but faithful version.

**Step 1: Write failing tests**

```python
# tests/test_judge.py
import numpy as np
from stlfrsv.judge import score_heatmap, HeatmapResult


def test_strong_del_signal():
    """A clear deletion signal should produce a high score."""
    # For a DEL: excess barcodes in upper-left and lower-right quadrants
    rng = np.random.default_rng(42)
    matrix = rng.poisson(lam=1, size=(20, 20))
    # Inject strong signal in q1 (upper-left) and q4 (lower-right)
    matrix[:10, :10] += 20
    matrix[10:, 10:] += 20
    result = score_heatmap(matrix, sv_type="DEL")
    assert result.score > 0
    assert result.status in ("PASS", "FAIL")


def test_no_signal_low_score():
    """Uniform matrix (no SV signal) should produce low/negative score."""
    matrix = np.ones((20, 20), dtype=int) * 5
    result = score_heatmap(matrix, sv_type="DEL")
    assert result.score <= 0


def test_heatmap_result_fields():
    matrix = np.ones((20, 20), dtype=int)
    result = score_heatmap(matrix, sv_type="DEL")
    assert isinstance(result, HeatmapResult)
    assert hasattr(result, "score")
    assert hasattr(result, "status")
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_judge.py -v`
Expected: FAIL

**Step 3: Implement judge.py**

```python
# src/stlfrsv/judge.py
"""Stage 5: Quality judgment of SV links using heatmap analysis."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import ranksums


@dataclass
class HeatmapResult:
    score: float
    status: str  # "PASS" or "FAIL"


def _quadrants(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Split a square matrix into 4 quadrants: q1(UL), q2(UR), q3(LL), q4(LR)."""
    mid = matrix.shape[0] // 2
    q1 = matrix[:mid, :mid]  # upper-left
    q2 = matrix[:mid, mid:]  # upper-right
    q3 = matrix[mid:, :mid]  # lower-left
    q4 = matrix[mid:, mid:]  # lower-right
    return q1, q2, q3, q4


def score_heatmap(matrix: np.ndarray, sv_type: str, pass_threshold: float = 20.0) -> HeatmapResult:
    """Score a barcode contact matrix for SV signal.

    Uses Wilcoxon rank-sum tests to compare quadrants.
    For DEL (RL): signal in q1 + q4 (diagonal), noise in q2 + q3 (off-diagonal).
    For DUP (LR): signal in q2 + q3, noise in q1 + q4.
    For INV (RR/LL): signal in q1 + q3 or q2 + q4.

    Mirrors the scoring logic from judge-link.pl lines 790-1377.
    """
    q1, q2, q3, q4 = _quadrants(matrix)

    match sv_type:
        case "DEL":
            signal = np.concatenate([q1.ravel(), q4.ravel()])
            noise = np.concatenate([q2.ravel(), q3.ravel()])
        case "DUP":
            signal = np.concatenate([q2.ravel(), q3.ravel()])
            noise = np.concatenate([q1.ravel(), q4.ravel()])
        case "INV":
            signal = np.concatenate([q1.ravel(), q3.ravel()])
            noise = np.concatenate([q2.ravel(), q4.ravel()])
        case _:
            # TRA or unknown: compare all quadrant pairs
            signal = np.concatenate([q1.ravel(), q4.ravel()])
            noise = np.concatenate([q2.ravel(), q3.ravel()])

    score = 0.0

    # Primary test: signal quadrants vs noise quadrants
    if signal.std() > 0 or noise.std() > 0:
        stat, pvalue = ranksums(signal, noise)
        if pvalue < 1e-5:
            score += 25.0
        elif pvalue < 1e-2:
            score += 15.0
        elif pvalue < 0.05:
            score += 5.0
        elif pvalue > 0.5:
            score -= 15.0

    # Secondary: check signal is actually elevated
    if np.mean(signal) > np.mean(noise) * 1.5:
        score += 5.0
    elif np.mean(signal) <= np.mean(noise):
        score -= 10.0

    status = "PASS" if score >= pass_threshold else "FAIL"
    return HeatmapResult(score=score, status=status)
```

**Step 4: Run tests**

Run: `pytest tests/test_judge.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/judge.py tests/test_judge.py
git commit -m "feat: add heatmap-based quality judgment (Stage 5)"
```

---

### Task 11: Heatmap Construction from BAM

**Files:**
- Modify: `src/stlfrsv/judge.py`
- Create: `tests/test_judge_bam.py`

Add the function that builds the barcode contact matrix from a BAM file around two breakpoint positions. This is what feeds into `score_heatmap`.

**Step 1: Write failing test**

```python
# tests/test_judge_bam.py
import numpy as np
from stlfrsv.judge import build_contact_matrix


def test_build_contact_matrix_shape():
    """Matrix should be n_bins x n_bins."""
    # Mock barcode positions: dict of barcode → list of positions
    barcode_positions_a = {1: [100, 200], 2: [150], 3: [300]}
    barcode_positions_b = {1: [5000], 2: [5100, 5200], 4: [5300]}
    matrix = build_contact_matrix(
        barcode_positions_a, barcode_positions_b,
        center_a=200, center_b=5100,
        window=5000, bin_size=500,
    )
    expected_bins = 2 * 5000 // 500  # 20
    assert matrix.shape == (expected_bins, expected_bins)


def test_shared_barcodes_produce_signal():
    """Barcodes present in both regions should create non-zero entries."""
    barcode_positions_a = {1: [200]}
    barcode_positions_b = {1: [5100]}
    matrix = build_contact_matrix(
        barcode_positions_a, barcode_positions_b,
        center_a=200, center_b=5100,
        window=5000, bin_size=500,
    )
    assert matrix.sum() > 0
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_judge_bam.py -v`
Expected: FAIL

**Step 3: Add build_contact_matrix to judge.py**

```python
# Add to src/stlfrsv/judge.py

def build_contact_matrix(
    barcode_positions_a: dict[int, list[int]],
    barcode_positions_b: dict[int, list[int]],
    center_a: int,
    center_b: int,
    window: int,
    bin_size: int,
) -> np.ndarray:
    """Build a 2D barcode contact matrix around two breakpoint positions.

    For each barcode present in both regions, increment the matrix cell
    corresponding to the binned positions of that barcode's reads.

    Mirrors the heatmap construction in judge-link.pl lines 376-551.
    """
    n_bins = 2 * window // bin_size
    matrix = np.zeros((n_bins, n_bins), dtype=int)

    start_a = center_a - window
    start_b = center_b - window

    shared_barcodes = set(barcode_positions_a.keys()) & set(barcode_positions_b.keys())

    for bc in shared_barcodes:
        for pos_a in barcode_positions_a[bc]:
            bin_a = (pos_a - start_a) // bin_size
            if not (0 <= bin_a < n_bins):
                continue
            for pos_b in barcode_positions_b[bc]:
                bin_b = (pos_b - start_b) // bin_size
                if not (0 <= bin_b < n_bins):
                    continue
                matrix[bin_a, bin_b] += 1

    return matrix
```

**Step 4: Run tests**

Run: `pytest tests/test_judge_bam.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/judge.py tests/test_judge_bam.py
git commit -m "feat: add barcode contact matrix construction"
```

---

### Task 12: Phase Splitting (Stage 4)

**Files:**
- Create: `src/stlfrsv/phase.py`
- Create: `tests/test_phase.py`

This mirrors `split-link.pl`: uses barcode overlap ratios to split links by haplotype. Optional stage — only runs if phase data is provided.

**Step 1: Write failing tests**

```python
# tests/test_phase.py
from stlfrsv.models import Segment, Cluster, Link
from stlfrsv.phase import split_by_haplotype


def _make_cluster(cid, chrom, pos, ori, barcodes):
    segs = [
        Segment(barcode=bc, chrom=chrom, start=pos, end=pos + 100, read_count=5, seg_index=i)
        for i, bc in enumerate(barcodes)
    ]
    return Cluster(cluster_id=cid, chrom=chrom, position=pos, orientation=ori, segments=segs)


def test_no_phase_data_passthrough():
    """Without phase data, links pass through unchanged."""
    c1 = _make_cluster(0, "chr1", 1000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=3)
    result = split_by_haplotype([link], phase_data=None)
    assert len(result) == 1
    assert result[0].phase is None


def test_phase_assignment():
    """With phase data, links get haplotype labels."""
    c1 = _make_cluster(0, "chr1", 1000, "R", [1, 2, 3, 4, 5])
    c2 = _make_cluster(1, "chr1", 50000, "L", [3, 4, 5, 6, 7])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=3)
    # Phase data: barcode → haplotype
    phase_data = {1: "H1", 2: "H1", 3: "H1", 4: "H2", 5: "H2", 6: "H2", 7: "H2"}
    result = split_by_haplotype([link], phase_data=phase_data)
    assert len(result) == 1
    assert result[0].phase is not None
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_phase.py -v`
Expected: FAIL

**Step 3: Implement phase.py**

```python
# src/stlfrsv/phase.py
"""Stage 4: Optional haplotype splitting of links using phase data."""
from __future__ import annotations

from collections import Counter

from stlfrsv.models import Link


def split_by_haplotype(
    links: list[Link],
    phase_data: dict[int, str] | None,
) -> list[Link]:
    """Assign haplotype labels to links based on barcode phase data.

    If phase_data is None, links pass through with phase=None.
    Otherwise, for each link, determine the majority haplotype of shared barcodes.

    Mirrors split-link.pl barcode overlap analysis.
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
            if count / total_phased >= 0.75:
                link.phase = majority_hap
            else:
                link.phase = "mixed"
        else:
            link.phase = "unphased"

    return links
```

**Step 4: Run tests**

Run: `pytest tests/test_phase.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/phase.py tests/test_phase.py
git commit -m "feat: add haplotype splitting (Stage 4)"
```

---

### Task 13: Region and Segment Filtering (Stage 6)

**Files:**
- Create: `src/stlfrsv/filter.py`
- Create: `tests/test_filter.py`

Mirrors `id_filter.pl` + `region_filter.pl`: remove clustered SVs and filter by blacklist/control regions.

**Step 1: Write failing tests**

```python
# tests/test_filter.py
from stlfrsv.models import Segment, Cluster, Link
from stlfrsv.filter import apply_filters, parse_bed, parse_bedpe


def _make_link(chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    return Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)


def test_no_filters_passthrough():
    link = _make_link("chr1", 1000, "R", "chr1", 50000, "L")
    result = apply_filters([link])
    assert len(result) == 1
    assert result[0].filters.get("blacklist") == "PASS"
    assert result[0].filters.get("control") == "PASS"


def test_blacklist_filters():
    link = _make_link("chr1", 5000, "R", "chr1", 50000, "L")
    blacklist = [("chr1", 4000, 6000)]
    result = apply_filters([link], blacklist=blacklist)
    assert result[0].filters["blacklist"] == "FAIL"


def test_control_list_filters():
    link = _make_link("chr1", 5000, "R", "chr1", 50000, "L")
    control = [("chr1", 4000, 6000, "chr1", 49000, 51000)]
    result = apply_filters([link], control_list=control)
    assert result[0].filters["control"] == "FAIL"


def test_parse_bed():
    lines = ["chr1\t1000\t2000\n", "chr2\t3000\t4000\n"]
    regions = parse_bed(lines)
    assert regions == [("chr1", 1000, 2000), ("chr2", 3000, 4000)]


def test_parse_bedpe():
    lines = ["chr1\t1000\t2000\tchr2\t3000\t4000\n"]
    regions = parse_bedpe(lines)
    assert regions == [("chr1", 1000, 2000, "chr2", 3000, 4000)]
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_filter.py -v`
Expected: FAIL

**Step 3: Implement filter.py**

```python
# src/stlfrsv/filter.py
"""Stage 6: Region and segment filtering."""
from __future__ import annotations

from stlfrsv.models import Link


def parse_bed(lines: list[str]) -> list[tuple[str, int, int]]:
    """Parse BED format lines into (chrom, start, end) tuples."""
    regions = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        regions.append((parts[0], int(parts[1]), int(parts[2])))
    return regions


def parse_bedpe(lines: list[str]) -> list[tuple[str, int, int, str, int, int]]:
    """Parse BEDPE format lines into (chr1, s1, e1, chr2, s2, e2) tuples."""
    regions = []
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        regions.append((parts[0], int(parts[1]), int(parts[2]), parts[3], int(parts[4]), int(parts[5])))
    return regions


def _in_region(chrom: str, pos: int, regions: list[tuple[str, int, int]]) -> bool:
    """Check if a position falls within any BED region."""
    return any(c == chrom and s <= pos <= e for c, s, e in regions)


def _in_control(
    chrom_a: str, pos_a: int, chrom_b: str, pos_b: int,
    control: list[tuple[str, int, int, str, int, int]],
) -> bool:
    """Check if a breakpoint pair matches any control BEDPE region."""
    for c1, s1, e1, c2, s2, e2 in control:
        if c1 == chrom_a and s1 <= pos_a <= e1 and c2 == chrom_b and s2 <= pos_b <= e2:
            return True
    return False


def apply_filters(
    links: list[Link],
    blacklist: list[tuple[str, int, int]] | None = None,
    control_list: list[tuple[str, int, int, str, int, int]] | None = None,
) -> list[Link]:
    """Apply blacklist and control list filters to links.

    Mirrors region_filter.pl. Sets link.filters["blacklist"] and
    link.filters["control"] to "PASS" or "FAIL".
    """
    for link in links:
        ca = link.cluster_a
        cb = link.cluster_b

        # Blacklist check
        if blacklist and (_in_region(ca.chrom, ca.position, blacklist) or
                          _in_region(cb.chrom, cb.position, blacklist)):
            link.filters["blacklist"] = "FAIL"
        else:
            link.filters["blacklist"] = "PASS"

        # Control list check
        if control_list and _in_control(ca.chrom, ca.position, cb.chrom, cb.position, control_list):
            link.filters["control"] = "FAIL"
        else:
            link.filters["control"] = "PASS"

    return links
```

**Step 4: Run tests**

Run: `pytest tests/test_filter.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/filter.py tests/test_filter.py
git commit -m "feat: add blacklist and control list filtering (Stage 6)"
```

---

### Task 14: Event Merging (Stage 7)

**Files:**
- Create: `src/stlfrsv/merge.py`
- Create: `tests/test_merge.py`

Mirrors `id_link.pl`: merge nearby breakpoints into SV events.

**Step 1: Write failing tests**

```python
# tests/test_merge.py
from stlfrsv.models import Cluster, Link, SVEvent
from stlfrsv.merge import merge_links


def _make_link(chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    return Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)


def test_single_link_single_event():
    link = _make_link("chr1", 10000, "R", "chr1", 50000, "L")
    events = merge_links([link], merge_distance=25000)
    assert len(events) == 1
    assert len(events[0].links) == 1


def test_nearby_links_merge():
    """Links within merge_distance should merge into one event."""
    l1 = _make_link("chr1", 10000, "R", "chr1", 50000, "L", score=25.0)
    l2 = _make_link("chr1", 11000, "R", "chr1", 51000, "L", score=20.0)
    events = merge_links([l1, l2], merge_distance=25000)
    assert len(events) == 1
    assert len(events[0].links) == 2


def test_distant_links_separate():
    """Links far apart should be separate events."""
    l1 = _make_link("chr1", 10000, "R", "chr1", 50000, "L")
    l2 = _make_link("chr1", 200000, "R", "chr1", 400000, "L")
    events = merge_links([l1, l2], merge_distance=25000)
    assert len(events) == 2


def test_max_links_per_event():
    """Events should not exceed max_links."""
    links = [
        _make_link("chr1", 10000 + i * 100, "R", "chr1", 50000 + i * 100, "L")
        for i in range(10)
    ]
    events = merge_links(links, merge_distance=25000, max_links=4)
    for event in events:
        assert len(event.links) <= 4


def test_event_ids_sequential():
    l1 = _make_link("chr1", 10000, "R", "chr1", 50000, "L")
    l2 = _make_link("chr2", 10000, "R", "chr2", 50000, "L")
    events = merge_links([l1, l2], merge_distance=25000)
    assert events[0].event_id == "S1"
    assert events[1].event_id == "S2"
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_merge.py -v`
Expected: FAIL

**Step 3: Implement merge.py**

```python
# src/stlfrsv/merge.py
"""Stage 7: Merge nearby breakpoints into SV events."""
from __future__ import annotations

from stlfrsv.models import Link, SVEvent


def merge_links(
    links: list[Link],
    merge_distance: int,
    max_links: int = 4,
) -> list[SVEvent]:
    """Merge nearby links into SV events.

    Two links are merged if both their A and B positions are within
    merge_distance of each other. Mirrors id_link.pl merge logic.
    """
    if not links:
        return []

    # Track which links have been assigned to events
    assigned = [False] * len(links)
    events: list[SVEvent] = []
    event_counter = 0

    for i, link_i in enumerate(links):
        if assigned[i]:
            continue

        group = [link_i]
        assigned[i] = True

        for j in range(i + 1, len(links)):
            if assigned[j]:
                continue
            if len(group) >= max_links:
                break

            link_j = links[j]
            # Check if both endpoints are within merge distance
            if (link_i.cluster_a.chrom == link_j.cluster_a.chrom and
                link_i.cluster_b.chrom == link_j.cluster_b.chrom and
                abs(link_i.cluster_a.position - link_j.cluster_a.position) <= merge_distance and
                abs(link_i.cluster_b.position - link_j.cluster_b.position) <= merge_distance):
                group.append(link_j)
                assigned[j] = True

        event_counter += 1
        events.append(SVEvent(event_id=f"S{event_counter}", links=group))

    return events
```

**Step 4: Run tests**

Run: `pytest tests/test_merge.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/merge.py tests/test_merge.py
git commit -m "feat: add SV event merging (Stage 7)"
```

---

### Task 15: VCF Output

**Files:**
- Create: `src/stlfrsv/vcf.py`
- Create: `tests/test_vcf.py`

**Step 1: Write failing tests**

```python
# tests/test_vcf.py
from io import StringIO
from stlfrsv.models import Cluster, Link, SVEvent
from stlfrsv.vcf import write_vcf


def _make_event(eid, chrom_a, pos_a, ori_a, chrom_b, pos_b, ori_b, shared=10, score=25.0):
    c1 = Cluster(cluster_id=0, chrom=chrom_a, position=pos_a, orientation=ori_a, segments=[])
    c2 = Cluster(cluster_id=1, chrom=chrom_b, position=pos_b, orientation=ori_b, segments=[])
    link = Link(cluster_a=c1, cluster_b=c2, shared_barcodes=shared, score=score)
    return SVEvent(event_id=eid, links=[link], filter_status="PASS")


def test_vcf_header():
    buf = StringIO()
    write_vcf([], buf)
    output = buf.getvalue()
    assert output.startswith("##fileformat=VCFv4.2")
    assert "##ALT=<ID=DEL" in output
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" in output


def test_vcf_del_record():
    event = _make_event("S1", "chr1", 10000, "R", "chr1", 50000, "L")
    buf = StringIO()
    write_vcf([event], buf)
    output = buf.getvalue()
    lines = [l for l in output.strip().split("\n") if not l.startswith("#")]
    assert len(lines) == 1
    fields = lines[0].split("\t")
    assert fields[0] == "chr1"  # CHROM
    assert fields[1] == "10000"  # POS
    assert fields[2] == "S1"  # ID
    assert "<DEL>" in fields[4]  # ALT
    assert "SVTYPE=DEL" in fields[7]  # INFO


def test_vcf_tra_record():
    event = _make_event("S2", "chr1", 10000, "R", "chr2", 50000, "L")
    buf = StringIO()
    write_vcf([event], buf)
    output = buf.getvalue()
    lines = [l for l in output.strip().split("\n") if not l.startswith("#")]
    fields = lines[0].split("\t")
    assert "SVTYPE=BND" in fields[7]
    assert "CHR2=chr2" in fields[7]
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_vcf.py -v`
Expected: FAIL

**Step 3: Implement vcf.py**

```python
# src/stlfrsv/vcf.py
"""VCF output for SV events."""
from __future__ import annotations

import io
from datetime import date

from stlfrsv.models import SVEvent


_VCF_HEADER = """##fileformat=VCFv4.2
##fileDate={date}
##source=stLFRsv
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##ALT=<ID=INV,Description="Inversion">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the variant">
##INFO=<ID=CHR2,Number=1,Type=String,Description="Mate chromosome for BND">
##INFO=<ID=POS2,Number=1,Type=Integer,Description="Mate position for BND">
##INFO=<ID=SHARED_BC,Number=1,Type=Integer,Description="Number of shared barcodes">
##INFO=<ID=NLINKS,Number=1,Type=Integer,Description="Number of supporting links">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"""


def write_vcf(events: list[SVEvent], output: io.TextIOBase) -> None:
    """Write SV events as VCF records."""
    output.write(_VCF_HEADER.format(date=date.today().strftime("%Y%m%d")))
    output.write("\n")

    for event in events:
        link = event.primary_link
        chrom = event.chrom_a
        pos = event.pos_a
        sv_type = event.sv_type
        quality = f"{event.quality:.0f}"
        filt = event.filter_status if event.filter_status != "." else "."

        info_parts = []

        if sv_type == "TRA":
            info_parts.append("SVTYPE=BND")
            info_parts.append(f"CHR2={event.chrom_b}")
            info_parts.append(f"POS2={event.pos_b}")
            alt = f"N[{event.chrom_b}:{event.pos_b}["
        else:
            info_parts.append(f"SVTYPE={sv_type}")
            info_parts.append(f"END={event.pos_b}")
            svlen = event.pos_b - event.pos_a
            if sv_type == "DEL":
                svlen = -svlen
            info_parts.append(f"SVLEN={svlen}")
            alt = f"<{sv_type}>"

        info_parts.append(f"SHARED_BC={link.shared_barcodes}")
        info_parts.append(f"NLINKS={len(event.links)}")
        info = ";".join(info_parts)

        output.write(f"{chrom}\t{pos}\t{event.event_id}\tN\t{alt}\t{quality}\t{filt}\t{info}\n")
```

**Step 4: Run tests**

Run: `pytest tests/test_vcf.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/vcf.py tests/test_vcf.py
git commit -m "feat: add VCF output writer"
```

---

### Task 16: CLI Entry Point

**Files:**
- Create: `src/stlfrsv/cli.py`
- Create: `tests/test_cli.py`

**Step 1: Write failing tests**

```python
# tests/test_cli.py
import subprocess
import sys


def test_cli_help():
    result = subprocess.run(
        [sys.executable, "-m", "stlfrsv", "--help"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0
    assert "--bam" in result.stdout
    assert "--output" in result.stdout


def test_cli_missing_required_args():
    result = subprocess.run(
        [sys.executable, "-m", "stlfrsv"],
        capture_output=True, text=True,
    )
    assert result.returncode != 0
```

**Step 2: Run tests to verify they fail**

Run: `pytest tests/test_cli.py -v`
Expected: FAIL

**Step 3: Implement cli.py and __main__.py**

```python
# src/stlfrsv/cli.py
"""Command-line interface for stLFRsv."""
from __future__ import annotations

import argparse
import logging
import sys

logger = logging.getLogger(__name__)


def build_parser() -> argparse.ArgumentParser:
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
    parser = build_parser()
    args = parser.parse_args(argv)

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )

    from stlfrsv.io import read_pairs_from_bam
    from stlfrsv.segment import segment_reads
    from stlfrsv.stats import fit_gap_distribution, compute_auto_params, compute_segment_frequency
    from stlfrsv.cluster import cluster_segments
    from stlfrsv.link import find_links
    from stlfrsv.phase import split_by_haplotype
    from stlfrsv.judge import score_heatmap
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
    links = split_by_haplotype(links, phase_data=None)  # TODO: load phase files

    # Stage 5: Judge (simplified — score = shared_barcodes for now)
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
```

Also create `src/stlfrsv/__main__.py`:

```python
# src/stlfrsv/__main__.py
from stlfrsv.cli import main

main()
```

**Step 4: Run tests**

Run: `pytest tests/test_cli.py -v`
Expected: All PASS

**Step 5: Commit**

```bash
git add src/stlfrsv/cli.py src/stlfrsv/__main__.py tests/test_cli.py
git commit -m "feat: add CLI entry point with full pipeline orchestration"
```

---

### Task 17: Full Test Suite Pass

**Files:** None new — ensure all tests pass together.

**Step 1: Run full test suite**

Run: `pytest tests/ -v`
Expected: All PASS

**Step 2: Verify the CLI runs end-to-end**

Run: `stlfrsv --help`
Expected: Shows help text with all parameters

**Step 3: Commit any fixes needed**

---

## Implementation Order Summary

| Task | Component | Dependencies |
|------|-----------|-------------|
| 1 | Scaffolding | — |
| 2 | Data models | 1 |
| 3 | Barcode parsing | 1 |
| 4 | Stats helpers | 1 |
| 5 | Segmentation algorithm | 2 |
| 6 | BAM reading | 3, 5 |
| 7 | Clustering | 2 |
| 8 | Linking | 2, 7 |
| 9 | Segment frequency | 4 |
| 10 | Heatmap scoring | 2 |
| 11 | Heatmap from BAM | 10 |
| 12 | Phase splitting | 2 |
| 13 | Filtering | 2 |
| 14 | Merging | 2 |
| 15 | VCF output | 2 |
| 16 | CLI | All above |
| 17 | Full test pass | All above |
