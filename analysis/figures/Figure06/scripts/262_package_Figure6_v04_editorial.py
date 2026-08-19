#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
from pathlib import Path
import zipfile


BUNDLE = Path(__file__).resolve().parents[1]
OUTPUT = BUNDLE / "outputs/Figure6_v04_editorial_submission_bundle.zip"
MANIFEST = BUNDLE / "provenance/Figure6_v04_editorial_artifact_manifest.tsv"

INCLUDED_ROOTS = ["QA", "docs", "inputs", "outputs", "scripts", "source_data"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def files_to_package() -> list[Path]:
    files: list[Path] = []
    for directory_name in INCLUDED_ROOTS:
        directory = BUNDLE / directory_name
        if not directory.exists():
            continue
        files.extend(path for path in directory.rglob("*") if path.is_file())
    return sorted(
        path
        for path in files
        if path != OUTPUT and path != MANIFEST and "pdf_render" not in path.parts
        and "__pycache__" not in path.parts
        and "matplotlib_cache" not in path.parts
        and path.suffix != ".pyc"
    )


def main() -> None:
    files = files_to_package()
    if not files:
        raise RuntimeError("No Figure 6 v04 artifacts found")

    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["artifact", "bytes", "sha256"], delimiter="\t")
        writer.writeheader()
        for path in files:
            writer.writerow(
                {
                    "artifact": str(path.relative_to(BUNDLE)),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )

    package_files = files + [MANIFEST]
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(OUTPUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in package_files:
            archive.write(path, arcname=str(path.relative_to(BUNDLE)))
    print(OUTPUT)


if __name__ == "__main__":
    main()
