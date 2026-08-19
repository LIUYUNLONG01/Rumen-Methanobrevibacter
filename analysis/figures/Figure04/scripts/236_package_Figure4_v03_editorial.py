#!/usr/bin/env python3
"""Create the self-contained Figure 4 v03 editorial archive."""

from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import zipfile

import pandas as pd


VERSION = "v03_editorial"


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
    files: list[Path] = []
    for directory in [
        "inputs",
        "source_data",
        "outputs/structure_renders_v03_editorial",
        "outputs/panels_v03_editorial",
    ]:
        files.extend(path for path in (root / directory).rglob("*") if path.is_file())
    files.extend(
        [
            root / "scripts/234_render_Figure4_structures_v03_editorial.py",
            root / "scripts/235_assemble_Figure4_v03_editorial.py",
            root / "scripts/236_package_Figure4_v03_editorial.py",
            root / "scripts/237_run_Figure4_v03_editorial.sh",
            root / "docs/Figure4_v03_editorial_release_notes.md",
            root / "QA/Figure4_v03_editorial_data_and_render_QA.tsv",
            root / "provenance/Figure4_v03_editorial_artifact_manifest.tsv",
        ]
    )
    stem = root / "outputs/Figure4_HypA_structural_divergence_v03_editorial"
    files.extend(stem.with_suffix(extension) for extension in [".pdf", ".svg", ".png"])
    files.append(root / "outputs/Figure4_HypA_structural_divergence_v03_editorial_preview.png")
    unique = sorted(set(files))
    missing = [path for path in unique if not path.exists()]
    if missing:
        raise FileNotFoundError(f"missing package inputs: {missing}")
    return unique


def main() -> None:
    args = parse_args()
    root = args.project_dir.resolve()
    output = root / "outputs/Figure4_v03_editorial_submission_bundle.zip"
    temporary = output.with_suffix(".zip.tmp")
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for path in collect(root):
            archive.write(path, arcname=str(path.relative_to(root)))
    os.replace(temporary, output)
    pd.DataFrame(
        [{"artifact": str(output.relative_to(root)), "bytes": output.stat().st_size, "sha256": sha256(output)}]
    ).to_csv(
        root / "provenance/Figure4_v03_editorial_submission_bundle_SHA256.tsv",
        sep="\t",
        index=False,
    )
    print(output)


if __name__ == "__main__":
    main()
