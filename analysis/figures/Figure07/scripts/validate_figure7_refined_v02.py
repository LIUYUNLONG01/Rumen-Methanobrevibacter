#!/usr/bin/env python3
"""Validate Figure 7 data integrity and publication-file exports."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "source_data"
OUTPUTS = ROOT / "outputs"
PANELS = OUTPUTS / "panels"
QA = ROOT / "QA"
BASE = OUTPUTS / "Figure7_3NOP_structure_dependent_accommodation_v02"
EXPECTED_TOTALS = [0, 2, 1, 5, 2, 4]
PANEL_STEMS = [
    "Figure7a_strict_pose_retention_v02",
    "Figure7b_access_accommodation_v02",
    "Figure7c_matched_pocket_views_v02",
    "Figure7d_sidechain_displacement_v02",
    "Figure7e_gate_anchor_variability_v02",
]


def image_nonwhite_fraction(path: Path) -> float:
    with Image.open(path) as image:
        rgb = np.asarray(image.convert("RGB"))
    return float(np.mean(np.any(rgb < 248, axis=2)))


def main() -> None:
    checks: list[dict[str, object]] = []

    def check(name: str, observed: object, expected: object) -> None:
        checks.append(
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if observed == expected else "FAIL",
            }
        )

    formal = pd.read_csv(DATA / "Figure7a_strict_retention_source_data_v02.tsv", sep="\t")
    totals = (
        formal.groupby("receptor_id", sort=True)["strict_consensus_count"].sum().astype(int).tolist()
    )
    check("formal_retention_totals", totals, EXPECTED_TOTALS)

    data_qa = pd.read_csv(QA / "Figure7_v02_data_QA.tsv", sep="\t")
    check("all_source_data_checks_pass", bool(data_qa["status"].eq("PASS").all()), True)

    expected_main = [BASE.with_suffix(ext) for ext in (".pdf", ".svg", ".png", ".tiff")]
    check("main_output_count", sum(path.is_file() for path in expected_main), 4)

    with Image.open(BASE.with_suffix(".png")) as image:
        check("main_png_dimensions", list(image.size), [4320, 5610])
        dpi = image.info.get("dpi", (0, 0))
        check("main_png_600dpi", all(abs(float(value) - 600.0) < 0.2 for value in dpi), True)
    nonwhite = image_nonwhite_fraction(BASE.with_suffix(".png"))
    check("main_png_nonblank", 0.03 < nonwhite < 0.60, True)

    with Image.open(BASE.with_suffix(".tiff")) as image:
        check("main_tiff_dimensions", list(image.size), [4320, 5610])
        compression = image.info.get("compression", getattr(image, "_compression", None))
        check("main_tiff_lzw", str(compression).lower(), "tiff_lzw")

    pdf_bytes = BASE.with_suffix(".pdf").read_bytes()
    check("main_pdf_header", pdf_bytes[:5], b"%PDF-")
    info = subprocess.run(
        ["pdfinfo", str(BASE.with_suffix(".pdf"))],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    pages = next(line.split(":", 1)[1].strip() for line in info.splitlines() if line.startswith("Pages:"))
    check("main_pdf_pages", pages, "1")

    svg = BASE.with_suffix(".svg").read_text(encoding="utf-8")
    for title in (
        "Strict retention varies by receptor",
        "Access and accommodation decouple",
        "Matched pocket views reveal receptor-specific 3-NOP accommodation",
        "Side-chain displacement across receptors",
        "Gate and anchor variability",
    ):
        check(f"svg_contains_{title[:18]}", title in svg, True)

    panel_files = [PANELS / f"{stem}.{ext}" for stem in PANEL_STEMS for ext in ("pdf", "png")]
    check("single_panel_output_count", sum(path.is_file() for path in panel_files), 10)
    for stem in PANEL_STEMS:
        fraction = image_nonwhite_fraction(PANELS / f"{stem}.png")
        check(f"{stem}_nonblank", 0.04 < fraction < 0.75, True)

    structure_sizes = []
    for path in sorted((ROOT / "structure_panels").glob("REP*_F430_3NOP_labelled_v02.png")):
        with Image.open(path) as image:
            structure_sizes.append(list(image.size))
    check("structure_panel_count", len(structure_sizes), 6)
    check("structure_source_dimensions", all(size == [2200, 1700] for size in structure_sizes), True)

    metadata = json.loads((QA / "Figure7_v02_build_metadata.json").read_text(encoding="utf-8"))
    check("shared_structure_crop", metadata["shared_structure_crop_box_pixels"], [283, 173, 1865, 1511])

    QA.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(checks)
    table.to_csv(QA / "Figure7_v02_export_QA.tsv", sep="\t", index=False)
    failed = table.loc[table["status"].ne("PASS")]
    if not failed.empty:
        raise SystemExit(f"Figure 7 validation failed:\n{failed.to_string(index=False)}")
    print(json.dumps({"status": "PASS", "checks": len(table), "nonwhite_fraction": nonwhite}))


if __name__ == "__main__":
    main()
