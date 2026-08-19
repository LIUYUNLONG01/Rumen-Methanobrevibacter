#!/usr/bin/env python3
"""Create a manifest and portable archive for the Figure 7 bundle."""

from __future__ import annotations

import hashlib
import zipfile
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT.parent / "Figure07_3NOP_static_accommodation_refined_v02.zip"
MANIFEST = ROOT / "QA" / "Figure7_v02_bundle_manifest.tsv"
INCLUDE_DIRS = ["source_data", "structure_panels", "scripts", "outputs", "QA", "docs"]
INCLUDE_FILES = ["README_CN.md", "environment.yml"]


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def included_files(include_manifest: bool = False) -> list[Path]:
    files: list[Path] = []
    for dirname in INCLUDE_DIRS:
        files.extend(path for path in (ROOT / dirname).rglob("*") if path.is_file())
    files.extend(ROOT / filename for filename in INCLUDE_FILES)
    files = [
        path
        for path in files
        if "__pycache__" not in path.parts
        and (include_manifest or path != MANIFEST)
        and not path.name.startswith(".")
    ]
    return sorted(set(files), key=lambda path: str(path.relative_to(ROOT)))


def main() -> None:
    rows = [
        {
            "relative_path": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "sha256": digest(path),
        }
        for path in included_files(include_manifest=False)
    ]
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(MANIFEST, sep="\t", index=False)

    with zipfile.ZipFile(ARCHIVE, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in included_files(include_manifest=True):
            archive.write(path, arcname=str(Path(ROOT.name) / path.relative_to(ROOT)))

    print(f"archive={ARCHIVE}")
    print(f"files={len(included_files(include_manifest=True))}")
    print(f"bytes={ARCHIVE.stat().st_size}")


if __name__ == "__main__":
    main()
