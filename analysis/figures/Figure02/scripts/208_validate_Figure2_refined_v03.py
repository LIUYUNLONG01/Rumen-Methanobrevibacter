#!/usr/bin/env python3
"""Validate Figure 2 refined v03 data locks and publication outputs."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from PIL import Image
from pypdf import PdfReader


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def close(observed: float, expected: float, tolerance: float = 1e-9) -> bool:
    return math.isclose(observed, expected, rel_tol=tolerance, abs_tol=tolerance)


def main() -> int:
    base = Path(__file__).resolve().parents[1]
    source = base / "source_data"
    outputs = base / "outputs"
    panels = outputs / "single_panels_v03"
    qa = base / "QA"
    qa.mkdir(parents=True, exist_ok=True)

    checks: list[dict[str, Any]] = []

    def record(check_id: str, passed: bool, detail: str, severity: str = "error") -> None:
        checks.append(
            {
                "check_id": check_id,
                "passed": bool(passed),
                "severity": severity,
                "detail": detail,
            }
        )

    # Frozen numerical locks.
    heaps = read_tsv(source / "Figure2a_heaps_summary_v02.tsv")
    primary = next(row for row in heaps if row["cohort_id"] == "R146_ALL_MEMBER_CLUSTER")
    record("panel_a::gamma", close(float(primary["heaps_gamma_median"]), 0.3275397483513169), primary["heaps_gamma_median"])
    record("panel_a::gamma_q025", close(float(primary["heaps_gamma_q025"]), 0.240704721491984), primary["heaps_gamma_q025"])
    record("panel_a::gamma_q975", close(float(primary["heaps_gamma_q975"]), 0.4151901553603263), primary["heaps_gamma_q975"])
    record("panel_a::final_increment", close(float(primary["mean_families_added_by_final_unit"]), 10.62), primary["mean_families_added_by_final_unit"])

    audit = read_tsv(source / "Figure2b_family_universe_audit_v02.tsv")
    audit_counts = {row["category"]: int(row["family_count"]) for row in audit}
    record("panel_b::complete_universe", int(audit[0]["denominator"]) == 17673, audit[0]["denominator"])
    record("panel_b::assigned", audit_counts["Assigned orthogroups"] == 7782, str(audit_counts["Assigned orthogroups"]))
    record("panel_b::unassigned", audit_counts["Unassigned singleton families"] == 9891, str(audit_counts["Unassigned singleton families"]))
    record(
        "panel_b::display_universe",
        audit_counts["Assigned, non-short-dominated families used for openness"] == 6777,
        str(audit_counts["Assigned, non-short-dominated families used for openness"]),
    )

    spectrum = read_tsv(source / "Figure2b_quality_aware_frequency_spectrum_v02.tsv")
    collapsed: dict[tuple[str, str], int] = {}
    for row in spectrum:
        key = (row["cohort_id"], row["display_stratum"])
        collapsed[key] = collapsed.get(key, 0) + int(row["family_count"])
    expected_spectrum = {
        ("R146_ALL_MEMBER_CLUSTER", ">=90% prevalence"): 128,
        ("R146_ALL_MEMBER_CLUSTER", "Shell (15-<90%)"): 1707,
        ("R146_ALL_MEMBER_CLUSTER", "Cloud (2-<15%)"): 2180,
        ("R146_ALL_MEMBER_CLUSTER", "Rare/singleton (<2%)"): 2762,
        ("R146_ALL_MEMBER_CLUSTER", "Not detected"): 0,
        ("R85_HQMQ_CLUSTER", ">=90% prevalence"): 902,
        ("R85_HQMQ_CLUSTER", "Shell (15-<90%)"): 1016,
        ("R85_HQMQ_CLUSTER", "Cloud (2-<15%)"): 2539,
        ("R85_HQMQ_CLUSTER", "Rare/singleton (<2%)"): 2048,
        ("R85_HQMQ_CLUSTER", "Not detected"): 272,
    }
    for key, expected in expected_spectrum.items():
        observed = collapsed.get(key)
        record(f"panel_b::spectrum::{key[0]}::{key[1]}", observed == expected, f"observed={observed}; expected={expected}")

    correlation = read_tsv(source / "Figure2c_correlation_summary_v02.tsv")[0]
    record("panel_c::n", int(correlation["n_genomes"]) == 447, correlation["n_genomes"])
    record("panel_c::rho", close(float(correlation["Spearman_rho"]), 0.922600257949487), correlation["Spearman_rho"])
    record("panel_c::p", close(float(correlation["p_value"]), 3.3279453494132887e-186), correlation["p_value"])

    tiers = {row["set_id"]: int(row["family_count"]) for row in read_tsv(source / "Figure2d_persistent_family_tiers_v02.tsv")}
    for tier, expected in {
        "Tier_A": 248,
        "Tier_B": 683,
        "Tier_C": 1147,
        "Tier_B_stable_single_copy": 162,
    }.items():
        record(f"panel_d::{tier}", tiers.get(tier) == expected, f"observed={tiers.get(tier)}; expected={expected}")

    modules = read_tsv(source / "Figure2e_MCRII_accessory_modules_v02.tsv")
    record("panel_e::display_rows", len(modules) == 12, f"rows={len(modules)}")
    tier1_families = sum(int(row["family_count"]) for row in modules if row["tier_label"] == "Tier 1")
    tier2_families = sum(int(row["family_count"]) for row in modules if row["tier_label"] == "Tier 2")
    record("panel_e::tier1_families", tier1_families == 12, f"observed={tier1_families}; expected=12")
    record("panel_e::tier2_families", tier2_families == 3, f"observed={tier2_families}; expected=3")
    hypa = [row for row in modules if row["module_label"].startswith("HypA-like")]
    hypa_ok = (
        len(hypa) == 1
        and hypa[0]["case_count"] == "8"
        and hypa[0]["control_count"] == "0"
        and hypa[0]["MCRII_clusters_within20kb_from_annotation"] == "8"
        and hypa[0]["repeated_MCRII_neighborhood_linkage"] == "True"
    )
    record("panel_e::HypA_lock", hypa_ok, json.dumps(hypa, ensure_ascii=False)[:800])
    min_q = min(float(row["minimum_phylo_bootstrap_q"]) for row in modules)
    record("panel_e::no_q_below_0.05", min_q >= 0.05, f"minimum q={min_q:.12f}")

    # File and render locks.
    full_stem = "Figure2_pangenome_refined_v03"
    required_full = [outputs / f"{full_stem}.{ext}" for ext in ("pdf", "svg", "png", "tiff")]
    required_full.append(outputs / f"{full_stem}_preview.png")
    for path in required_full:
        record(
            f"file::{path.relative_to(base)}",
            path.is_file() and path.stat().st_size > 0,
            f"bytes={path.stat().st_size if path.exists() else 0}",
        )

    panel_specs = {
        "a": (68, 62),
        "b": (72, 66),
        "c": (56, 62),
        "d": (67, 65),
        "e": (116, 62),
    }
    for panel_id in panel_specs:
        for ext in ("pdf", "svg", "png", "tiff"):
            path = panels / f"Figure2{panel_id}_refined_v03.{ext}"
            record(
                f"file::{path.relative_to(base)}",
                path.is_file() and path.stat().st_size > 0,
                f"bytes={path.stat().st_size if path.exists() else 0}",
            )

    def check_raster(path: Path, width_mm: float, height_mm: float, dpi_expected: float = 600.0) -> None:
        with Image.open(path) as image:
            observed_size = image.size
            observed_dpi = image.info.get("dpi", (None, None))
        expected_size = (
            round(width_mm / 25.4 * dpi_expected),
            round(height_mm / 25.4 * dpi_expected),
        )
        size_ok = all(abs(a - b) <= 2 for a, b in zip(observed_size, expected_size))
        record(f"raster_size::{path.relative_to(base)}", size_ok, f"observed={observed_size}; expected={expected_size}")
        dpi_ok = observed_dpi[0] is not None and all(abs(float(value) - dpi_expected) < 1.0 for value in observed_dpi)
        record(f"raster_dpi::{path.relative_to(base)}", dpi_ok, f"dpi={observed_dpi}")

    check_raster(outputs / f"{full_stem}.png", 183, 137)
    check_raster(outputs / f"{full_stem}.tiff", 183, 137)
    for panel_id, (width_mm, height_mm) in panel_specs.items():
        check_raster(panels / f"Figure2{panel_id}_refined_v03.png", width_mm, height_mm)
        check_raster(panels / f"Figure2{panel_id}_refined_v03.tiff", width_mm, height_mm)

    pdf_path = outputs / f"{full_stem}.pdf"
    document = PdfReader(pdf_path)
    record("pdf::one_page", len(document.pages) == 1, f"pages={len(document.pages)}")
    page = document.pages[0]
    width_mm = float(page.mediabox.width) * 25.4 / 72.0
    height_mm = float(page.mediabox.height) * 25.4 / 72.0
    record("pdf::trim_size", abs(width_mm - 183) < 0.2 and abs(height_mm - 137) < 0.2, f"{width_mm:.3f} x {height_mm:.3f} mm")
    extracted = page.extract_text() or ""
    font_resources = page["/Resources"].get("/Font", {})
    base_fonts = [str(ref.get_object().get("/BaseFont", "")) for ref in font_resources.values()]
    record(
        "pdf::fonts_subset_embedded",
        bool(base_fonts) and all("+" in name for name in base_fonts),
        ", ".join(base_fonts),
    )
    record("pdf::vector_only", len(page.images) == 0, f"embedded_raster_images={len(page.images)}")

    required_text = [
        "Open pangenome across ANI clusters",
        "Quality-aware family-frequency spectrum",
        "Completeness and family richness",
        "Nested persistent-family evidence tiers",
        "MCRII-associated accessory candidate modules",
        "1,707",
        "2,180",
        "2,762",
        "902",
        "1,016",
        "2,539",
        "2,048",
        "Tier C  1,147",
        "Tier B  683",
        "Tier A  248",
        "HypA-like metallochaperone",
    ]
    for label in required_text:
        record(f"pdf_text::{label}", label in extracted, f"present={label in extracted}")

    failures = [item for item in checks if not item["passed"] and item["severity"] == "error"]
    warnings = [item for item in checks if not item["passed"] and item["severity"] == "warning"]

    tsv_path = qa / "Figure2_refined_v03_validation.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["check_id", "passed", "severity", "detail"], delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)

    summary = {
        "figure": "Figure2_pangenome_refined_v03",
        "checks": len(checks),
        "passed": sum(item["passed"] for item in checks),
        "failed": len(failures),
        "warnings": len(warnings),
        "status": "PASS" if not failures else "FAIL",
        "trim_size_mm": [round(width_mm, 3), round(height_mm, 3)],
    }
    (qa / "Figure2_refined_v03_validation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    manifest_targets = sorted(
        [path for path in source.glob("Figure2*.tsv") if path.is_file()]
        + [base / "scripts" / "207_render_Figure2_pangenome_refined_v03.R", Path(__file__).resolve()]
        + [
            base / "README_Figure2_refined_v03.md",
            base / "manuscript" / "Figure2_legend_refined_v03.md",
            base / "QA" / "Figure2_refined_v03_manual_visual_QA.md",
            base / "provenance" / "Figure2_refined_v03_version_lock.json",
        ]
        + [path for path in outputs.rglob("Figure2*refined_v03.*") if path.is_file()]
    )
    with (qa / "Figure2_refined_v03_sha256.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sha256", "bytes", "relative_path"])
        for path in manifest_targets:
            writer.writerow([sha256(path), path.stat().st_size, path.relative_to(base)])

    print(json.dumps(summary, ensure_ascii=False))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
