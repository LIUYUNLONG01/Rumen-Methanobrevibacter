#!/usr/bin/env python3
"""Numerical and rendered-artifact QA for the corrected 200-ns Figure 8 release."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image
from pypdf import PdfReader


FIGURE_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
OUTPUTS = FIGURE_ROOT / "outputs"
QA = FIGURE_ROOT / "QA"
TMP = QA / "pdf_render_check"

BASES = {
    "main": OUTPUTS / "Figure8_same_3NOP_cross_MCR_dynamics_200ns_v01",
    "extended": OUTPUTS / "ExtendedData8_MD_200ns_contacts_convergence_QA_v01",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def relative(path: Path) -> str:
    return str(path.resolve().relative_to(REPO_ROOT.resolve()))


def edge_ink_fraction(image: Image.Image, width: int = 12) -> float:
    array = np.asarray(image.convert("RGB"))
    edge = np.concatenate(
        [
            array[:width, :, :].reshape(-1, 3),
            array[-width:, :, :].reshape(-1, 3),
            array[:, :width, :].reshape(-1, 3),
            array[:, -width:, :].reshape(-1, 3),
        ],
        axis=0,
    )
    return float(np.any(edge < 245, axis=1).mean())


def validate_raster(path: Path, minimum_width: int, minimum_height: int) -> dict[str, object]:
    with Image.open(path) as image:
        width, height = image.size
        dpi = image.info.get("dpi", (None, None))
        border_fraction = edge_ink_fraction(image)
        if width < minimum_width or height < minimum_height:
            raise AssertionError(f"{path.name}: raster dimensions are too small")
        if border_fraction > 0.002:
            raise AssertionError(
                f"{path.name}: possible edge clipping, border ink fraction={border_fraction}"
            )
        extrema = image.convert("L").getextrema()
        if extrema is None or extrema[0] > 245:
            raise AssertionError(f"{path.name}: rendered image is blank")
        return {
            "width_px": width,
            "height_px": height,
            "dpi_x": float(dpi[0]) if dpi[0] is not None else None,
            "dpi_y": float(dpi[1]) if dpi[1] is not None else None,
            "edge_ink_fraction": border_fraction,
            "grayscale_extrema": list(extrema),
        }


def validate_pdf(path: Path, expected_text: str, render_prefix: Path) -> dict[str, object]:
    reader = PdfReader(path)
    if len(reader.pages) != 1:
        raise AssertionError(f"{path.name}: expected a single-page PDF")
    text = reader.pages[0].extract_text() or ""
    if expected_text not in text:
        raise AssertionError(f"{path.name}: expected title was not recoverable")
    if "mcrDG-fusion" in text:
        raise AssertionError(f"{path.name}: obsolete REP04 label detected")
    subprocess.run(
        [
            "pdftoppm",
            "-singlefile",
            "-r",
            "180",
            "-png",
            str(path),
            str(render_prefix),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    render = render_prefix.with_suffix(".png")
    render_qa = validate_raster(render, 1200, 1600)
    box = reader.pages[0].mediabox
    return {
        "pages": len(reader.pages),
        "width_points": float(box.width),
        "height_points": float(box.height),
        "text_characters": len(text),
        "render_check": render_qa,
    }


def validate_svg(path: Path, expected_text: str) -> dict[str, object]:
    text = path.read_text(encoding="utf-8")
    if expected_text not in text:
        raise AssertionError(f"{path.name}: expected title is absent")
    if "mcrDG-fusion" in text:
        raise AssertionError(f"{path.name}: obsolete REP04 label detected")
    if "<svg" not in text or len(text) < 10000:
        raise AssertionError(f"{path.name}: invalid or unexpectedly small SVG")
    return {"characters": len(text)}


def main() -> None:
    QA.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    report: dict[str, object] = {
        "schema_version": "figure8-200ns-render-QA-v01",
        "status": "PASS",
        "artifacts": {},
    }
    titles = {
        "main": "Receptor- and pose-dependent 3-NOP dynamics",
        "extended": "Window stability, homologous contacts and convergence quality control",
    }
    for key, base in BASES.items():
        png = base.with_suffix(".png")
        tiff = base.with_suffix(".tiff")
        pdf = base.with_suffix(".pdf")
        svg = base.with_suffix(".svg")
        for path in (png, tiff, pdf, svg):
            if not path.is_file() or path.stat().st_size == 0:
                raise AssertionError(f"missing artifact: {path}")
        report["artifacts"][key] = {
            "png": validate_raster(png, 4000, 5500),
            "tiff": validate_raster(tiff, 4000, 5500),
            "pdf": validate_pdf(pdf, titles[key], TMP / key),
            "svg": validate_svg(svg, titles[key]),
            "sha256": {
                path.suffix.lstrip("."): sha256(path) for path in (png, tiff, pdf, svg)
            },
        }

    main_panels = list((OUTPUTS / "single_panels/Figure08_200ns_v01").glob("*.pdf"))
    extended_panels = list(
        (OUTPUTS / "single_panels/ExtendedData08_200ns_v01").glob("*.pdf")
    )
    if len(main_panels) != 9 or len(extended_panels) != 8:
        raise AssertionError(
            f"unexpected single-panel counts: main={len(main_panels)}, extended={len(extended_panels)}"
        )
    report["single_panel_PDFs"] = {
        "main": len(main_panels),
        "extended": len(extended_panels),
    }

    report_path = QA / "Figure8_200ns_render_QA_v01.json"
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "status": "PASS",
                "report": relative(report_path),
                "main_panel_PDFs": len(main_panels),
                "extended_panel_PDFs": len(extended_panels),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
