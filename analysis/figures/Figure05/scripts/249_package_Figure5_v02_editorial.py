#!/usr/bin/env python3
"""Create the self-contained Figure 5 v02 editorial reproduction archive."""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import zipfile

import pandas as pd


VERSION = "v02_editorial"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", required=True, type=Path)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def collect(root: Path) -> list[Path]:
    paths: list[Path] = []
    explicit = [
        root / "scripts/247_render_Figure5_structures_v02_editorial.py",
        root / "scripts/248_assemble_Figure5_v02_editorial.py",
        root / "scripts/249_package_Figure5_v02_editorial.py",
        root / "scripts/250_run_Figure5_v02_editorial.sh",
        root / "docs/Figure5_v02_editorial_release_notes.md",
        root / "QA/Figure5_v02_editorial_data_and_render_QA.tsv",
        root / "provenance/Figure5_v02_editorial_artifact_manifest.tsv",
    ]
    paths.extend(explicit)
    for directory in ["inputs", "source_data", "outputs/structure_renders_v02_editorial", "outputs/panels_v02_editorial"]:
        paths.extend(path for path in (root / directory).rglob("*") if path.is_file())
    stem = root / "outputs/Figure5_McrA_PTM_C452A_validation_v02_editorial"
    paths.extend(stem.with_suffix(extension) for extension in [".pdf", ".svg", ".png"])
    paths.append(root / "outputs/Figure5_McrA_PTM_C452A_validation_v02_editorial_preview.png")
    unique = sorted(set(paths))
    missing = [path for path in unique if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing package inputs: {missing}")
    return unique


def main() -> None:
    args = parse_args()
    root = args.project_dir.resolve()
    output = root / "outputs/Figure5_v02_editorial_submission_bundle.zip"
    temporary = output.with_suffix(".zip.tmp")
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for path in collect(root):
            archive.write(path, arcname=str(path.relative_to(root)))
    os.replace(temporary, output)
    checksum = pd.DataFrame(
        [{"artifact": str(output.relative_to(root)), "bytes": output.stat().st_size, "sha256": sha256(output)}]
    )
    checksum.to_csv(
        root / "provenance/Figure5_v02_editorial_submission_bundle_SHA256.tsv",
        sep="\t",
        index=False,
    )
    print(output)


if __name__ == "__main__":
    main()
