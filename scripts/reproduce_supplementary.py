#!/usr/bin/env python3
"""Rebuild and register Supplementary Figures S1-S10."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "analysis/supplementary"
CODE = PACKAGE / "05_code"
READY = PACKAGE / "01_submission_ready"
DESTINATION = ROOT / "figures/supplementary"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing them")
    args = parser.parse_args()

    env = os.environ.copy()
    cache = ROOT / ".cache/matplotlib"
    cache.mkdir(parents=True, exist_ok=True)
    env.setdefault("MPLCONFIGDIR", str(cache))
    scripts = [
        "assemble_supplementary_figures_v05.py",
        "export_single_panels_v05.py",
        "qa_supplementary_v05.py",
        "build_package_manifest_v05.py",
    ]
    for name in scripts:
        command = [sys.executable, str(CODE / name)]
        print("$ " + " ".join(command), flush=True)
        if not args.dry_run:
            subprocess.run(command, cwd=PACKAGE, env=env, check=True)
    if args.dry_run:
        return 0

    pdfs = sorted(READY.glob("SupplementaryFigureS*_v05.pdf"))
    if len(pdfs) != 10:
        raise RuntimeError(f"Expected 10 supplementary PDFs, observed {len(pdfs)}")
    DESTINATION.mkdir(parents=True, exist_ok=True)
    for source in pdfs:
        shutil.copy2(source, DESTINATION / source.name)
    print(f"Registered {len(pdfs)} supplementary figures in {DESTINATION.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
