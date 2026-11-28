#!/usr/bin/env python3
"""Count FASTQ records in one or more files (plain or gzipped)."""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def count_records(path: Path) -> int:
    n = 0
    with open_text(path) as handle:
        for i, _line in enumerate(handle):
            if i % 4 == 0:
                n += 1
    return n


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", nargs="+", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    total = sum(count_records(path) for path in args.fastq)
    args.out.write_text(f"{total}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
