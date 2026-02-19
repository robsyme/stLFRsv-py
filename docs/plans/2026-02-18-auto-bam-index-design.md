# Auto BAM Indexing Design

**Date:** 2026-02-18
**Status:** Proposed

## Problem

`read_pairs_from_bam()` calls `bam.fetch()` which requires a BAM index (`.bai` file). If the index is missing, pysam raises an unhandled `ValueError` with a cryptic stack trace. The `--bam` help text says "Sorted, indexed BAM" but nothing enforces or assists with that requirement.

## Decision

Automatically create the BAM index when it is missing. If indexing fails (e.g. unsorted BAM), exit with a clear error message.

### Behavior

- **Index exists:** No change to current behavior.
- **Index missing, BAM is sorted:** Create the index silently, log at `info` level, continue.
- **Index missing, BAM is unsorted:** Exit with a clear error message telling the user to sort the BAM first.

### Design choices

| Choice | Decision | Rationale |
|--------|----------|-----------|
| Auto-index vs error | Auto-index silently | Minimizes friction; logging covers traceability |
| Auto-sort unsorted BAMs | No, error clearly | Sorting is expensive and the user's responsibility |
| Code placement | `io.py`, inside `read_pairs_from_bam` | Co-locates the check with the code that needs the index |

## Implementation

### New function in `src/stlfrsv/io.py`

```python
def ensure_bam_index(bam_path: str) -> None:
    """Create a BAM index if one does not already exist."""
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
```

### Integration

Call `ensure_bam_index(bam_path)` at the top of `read_pairs_from_bam()`, before opening the BAM.

### Changes summary

| File | Change |
|------|--------|
| `src/stlfrsv/io.py` | Add `import os`, add `ensure_bam_index()`, call it in `read_pairs_from_bam()` |
| `tests/test_bam_reading.py` | Add 3 test cases (see below) |

### Tests

1. **Auto-index creation:** Write a sorted BAM without index, call `read_pairs_from_bam()`, assert `.bai` file is created and reads are returned.
2. **Existing index not recreated:** Write a BAM + index, record `.bai` mtime, call the function, assert mtime unchanged.
3. **Unsorted BAM gives clear error:** Write an unsorted BAM without index, call the function, assert `SystemExit` with message containing "coordinate-sorted".
