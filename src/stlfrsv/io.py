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
