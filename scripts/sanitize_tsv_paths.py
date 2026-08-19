#!/usr/bin/env python3
"""Replace absolute values in delimited tables with their basenames."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def sanitize(path: Path) -> int:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter=delimiter))
    replacements = 0
    for row in rows:
        for index, value in enumerate(row):
            if value.startswith("/"):
                row[index] = Path(value).name
                replacements += 1
    if replacements:
        with path.open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, delimiter=delimiter, lineterminator="\n").writerows(rows)
    return replacements


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=Path)
    args = parser.parse_args()
    for path in args.paths:
        count = sanitize(path)
        print(f"{path}\t{count}")


if __name__ == "__main__":
    main()
