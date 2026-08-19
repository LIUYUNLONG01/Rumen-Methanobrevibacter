#!/usr/bin/env python3
"""Verify downloaded Figshare candidate files against the server manifest."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


def digest(path: Path, algorithm: str) -> str:
    value = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release_dir", type=Path)
    parser.add_argument("--require-archives", action="store_true")
    args = parser.parse_args()
    root = args.release_dir.resolve()
    with (root / "MANIFEST_v01.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    checked = 0
    missing: list[str] = []
    failures: list[dict[str, object]] = []
    for row in rows:
        relative = row["artifact"]
        path = root / relative
        if not path.is_file():
            missing.append(relative)
            continue
        checked += 1
        observed = {
            "bytes": path.stat().st_size,
            "sha256": digest(path, "sha256"),
            "md5": digest(path, "md5"),
        }
        expected = {
            "bytes": int(row["bytes"]),
            "sha256": row["sha256"],
            "md5": row["md5"],
        }
        if observed != expected:
            failures.append({"artifact": relative, "observed": observed, "expected": expected})

    required_missing = missing if args.require_archives else [
        path for path in missing if not path.startswith("archives_REVIEW_RIGHTS_BEFORE_PUBLICATION/")
    ]
    report = {
        "status": "PASS" if not failures and not required_missing else "FAIL",
        "verified_files": checked,
        "missing_archive_candidates": [
            path for path in missing if path.startswith("archives_REVIEW_RIGHTS_BEFORE_PUBLICATION/")
        ],
        "required_missing": required_missing,
        "checksum_failures": failures,
    }
    print(json.dumps(report, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
