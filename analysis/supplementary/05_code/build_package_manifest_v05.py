#!/usr/bin/env python3
"""Write a size and SHA-256 manifest for publication assets and provenance files."""

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "06_legends_registry/package_manifest_SHA256_v05.tsv"
EXCLUDED_PARTS = {"work", "docx_render_v05"}

rows = ["relative_path\tbytes\tsha256"]
for path in sorted(p for p in ROOT.rglob("*") if p.is_file()):
    relative = path.relative_to(ROOT)
    if path == OUT or any(part in EXCLUDED_PARTS for part in relative.parts):
        continue
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    rows.append(f"{relative.as_posix()}\t{path.stat().st_size}\t{digest}")

OUT.write_text("\n".join(rows) + "\n")
print(f"Manifested {len(rows) - 1} files")
