#!/usr/bin/env python3
"""Validate Figure 2 v02 source-data, text, render, and version synchronization."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
from pathlib import Path
from typing import Any

from PIL import Image
import fitz


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def as_float(value: str) -> float:
    return float(value)


def close(a: float, b: float, tol: float = 1e-9) -> bool:
    return math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("base_dir", nargs="?", default=".")
    args = parser.parse_args()
    base = Path(args.base_dir).resolve()
    src = base / "source_data"
    qa = base / "QA"
    manuscript = base / "manuscript"
    outputs = base / "outputs"
    provenance = base / "provenance"
    qa.mkdir(parents=True, exist_ok=True)
    provenance.mkdir(parents=True, exist_ok=True)

    checks: list[dict[str, Any]] = []

    def record(check_id: str, passed: bool, detail: str, severity: str = "error") -> None:
        checks.append({"check_id": check_id, "passed": bool(passed), "severity": severity, "detail": detail})

    required = [
        src / "Figure2a_open_pangenome_curve_v02.tsv",
        src / "Figure2a_heaps_summary_v02.tsv",
        src / "Figure2b_family_universe_audit_v02.tsv",
        src / "Figure2b_quality_aware_frequency_spectrum_v02.tsv",
        src / "Figure2c_completeness_family_richness_v02.tsv",
        src / "Figure2c_correlation_summary_v02.tsv",
        src / "Figure2c_quality_tier_summary_v02.tsv",
        src / "Figure2d_persistent_family_tiers_v02.tsv",
        src / "Figure2e_MCRII_accessory_modules_v02.tsv",
        qa / "Figure2_key_metrics_v02.tsv",
        qa / "Figure2_expected_checks_v02.tsv",
        outputs / "Figure2_pangenome_integration_v02.pdf",
        outputs / "Figure2_pangenome_integration_v02.png",
        outputs / "Figure2_pangenome_integration_v02.svg",
        outputs / "Figure2_pangenome_integration_preview_v02.png",
        manuscript / "Figure2_legend_v02.md",
        manuscript / "Figure2_results_v02.md",
        manuscript / "Figure2_methods_v02.md",
        manuscript / "Figure2_version_sync_note_v02.md",
    ]
    for p in required:
        record(f"required::{p.relative_to(base)}", p.is_file() and p.stat().st_size > 0,
               f"exists={p.is_file()}, bytes={p.stat().st_size if p.exists() else 0}")

    expected_rows = read_tsv(qa / "Figure2_expected_checks_v02.tsv")
    failed_upstream = [r["check"] for r in expected_rows if r["passed"].strip().lower() != "true"]
    record("all_upstream_expected_checks_pass", not failed_upstream,
           "failed=" + (",".join(failed_upstream) if failed_upstream else "none"))

    metrics = {r["metric"]: as_float(r["value"]) for r in read_tsv(qa / "Figure2_key_metrics_v02.tsv")}
    exact_expected = {
        "input_genomes": 447,
        "ANI_clusters_all": 146,
        "ANI_clusters_HQMQ_supported": 85,
        "complete_family_universe": 17673,
        "assigned_orthogroups": 7782,
        "unassigned_singleton_families": 9891,
        "assigned_non_short_dominated_families": 6777,
        "Tier_A_families": 248,
        "Tier_B_families": 683,
        "Tier_C_families": 1147,
        "Tier_B_stable_single_copy": 162,
        "MCRII_case_clusters": 17,
        "MCRI_only_control_clusters": 59,
        "Tier1_non_MCR_candidates": 12,
        "Tier2_non_MCR_candidates": 3,
        "Tier1_presence_patterns": 9,
        "Tier2_presence_patterns": 3,
        "nonMCR_candidates_q_lt_0.05": 0,
        "HypA_case_clusters": 8,
        "HypA_control_clusters": 0,
        "HypA_linked_positive_clusters": 8,
    }
    for key, expected in exact_expected.items():
        observed = metrics.get(key, float("nan"))
        record(f"metric::{key}", close(observed, expected), f"observed={observed:g}; expected={expected:g}")

    record("metric::primary_heaps_gamma", close(metrics["primary_heaps_gamma"], 0.3275397483513169),
           f"observed={metrics['primary_heaps_gamma']:.12f}")
    record("metric::completeness_richness_rho", close(metrics["completeness_richness_rho"], 0.922600257949487),
           f"observed={metrics['completeness_richness_rho']:.12f}")
    record("metric::minimum_nonMCR_phylo_q", metrics["minimum_nonMCR_phylo_q"] >= 0.05,
           f"observed={metrics['minimum_nonMCR_phylo_q']:.12f}; must not be described as q<0.05")

    b_rows = read_tsv(src / "Figure2b_quality_aware_frequency_spectrum_v02.tsv")
    by_cohort: dict[str, int] = {}
    for r in b_rows:
        by_cohort[r["cohort_id"]] = by_cohort.get(r["cohort_id"], 0) + int(r["family_count"])
    for cohort in ("R146_ALL_MEMBER_CLUSTER", "R85_HQMQ_CLUSTER"):
        record(f"panel_b_total::{cohort}", by_cohort.get(cohort) == 6777,
               f"summed={by_cohort.get(cohort)}; expected=6777")

    e_rows = read_tsv(src / "Figure2e_MCRII_accessory_modules_v02.tsv")
    tier1_families = sum(int(r["family_count"]) for r in e_rows if r["tier_label"] == "Tier 1")
    tier2_families = sum(int(r["family_count"]) for r in e_rows if r["tier_label"] == "Tier 2")
    record("panel_e_tier1_12_families_9_patterns", tier1_families == 12 and sum(r["tier_label"] == "Tier 1" for r in e_rows) == 9,
           f"families={tier1_families}; patterns={sum(r['tier_label']=='Tier 1' for r in e_rows)}")
    record("panel_e_tier2_3_families_3_patterns", tier2_families == 3 and sum(r["tier_label"] == "Tier 2" for r in e_rows) == 3,
           f"families={tier2_families}; patterns={sum(r['tier_label']=='Tier 2' for r in e_rows)}")
    hypa = [r for r in e_rows if "HypA-like" in r["module_label"]]
    hypa_ok = len(hypa) == 1 and hypa[0]["case_count"] == "8" and hypa[0]["control_count"] == "0" and hypa[0]["MCRII_clusters_within20kb_from_annotation"] == "8"
    record("panel_e_HypA_specific_family_lock", hypa_ok, json.dumps(hypa, ensure_ascii=False)[:500])

    # Render checks: one-page vector PDF and 600-dpi full-size PNG.
    png = outputs / "Figure2_pangenome_integration_v02.png"
    with Image.open(png) as img:
        width, height = img.size
        dpi = img.info.get("dpi", (None, None))
    record("render_png_dimensions", abs(width - 4323) <= 2 and abs(height - 4016) <= 2,
           f"pixels={width}x{height}; expected approximately 4323x4016 for 183x170 mm at 600 dpi")
    if dpi[0] is not None:
        record("render_png_dpi", abs(float(dpi[0]) - 600) < 1.0 and abs(float(dpi[1]) - 600) < 1.0,
               f"dpi={dpi}")
    else:
        record("render_png_dpi", False, "PNG has no DPI metadata", severity="warning")

    pdf = outputs / "Figure2_pangenome_integration_v02.pdf"
    doc = fitz.open(pdf)
    page_count = doc.page_count
    rect = doc[0].rect if page_count else None
    doc.close()
    record("render_pdf_one_page", page_count == 1, f"pages={page_count}")
    if rect:
        width_mm = rect.width * 25.4 / 72
        height_mm = rect.height * 25.4 / 72
        record("render_pdf_dimensions", abs(width_mm - 183) < 0.5 and abs(height_mm - 170) < 0.5,
               f"size_mm={width_mm:.2f}x{height_mm:.2f}")

    # Text lock and anti-overclaim checks.
    text_files = list(manuscript.glob("Figure2_*_v02.md"))
    combined = "\n".join(p.read_text(encoding="utf-8") for p in text_files)
    required_phrases = [
        "17,673", "6,777", "γ = 0.328", "248", "683", "1,147", "162",
        "17 MCRII-positive", "59 MCRI-only", "8 of 17", "0 of 59", "q < 0.05",
        "candidate", "within 20 kb",
    ]
    for phrase in required_phrases:
        record(f"text_lock::{phrase}", phrase in combined, f"present={phrase in combined}")
    forbidden_unqualified = [
        "proves coevolution", "proved coevolution", "direct HypA–MCR interaction was demonstrated",
        "HypA delivers nickel to MCR", "MCRII dependency was established", "Tier C definitive core",
    ]
    for phrase in forbidden_unqualified:
        record(f"anti_overclaim::{phrase}", phrase.lower() not in combined.lower(), "forbidden phrase absent")

    # R runtime status is informational; Python reference renderer is the frozen tested path.
    rscript = shutil.which("Rscript")
    record("runtime::Rscript_available", rscript is not None,
           f"Rscript={rscript or 'not available'}; Python reference renderer is the tested frozen output",
           severity="warning")

    # Write check report.
    report_tsv = qa / "Figure2_version_sync_report_v02.tsv"
    with report_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["check_id", "passed", "severity", "detail"], delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)

    errors = [r for r in checks if r["severity"] == "error" and not r["passed"]]
    warnings = [r for r in checks if r["severity"] == "warning" and not r["passed"]]
    summary = {
        "figure_version": "v02",
        "status": "PASS" if not errors else "FAIL",
        "error_failures": len(errors),
        "warning_failures": len(warnings),
        "tested_render_engine": "Python/Matplotlib reference renderer",
        "r_renderer_runtime_tested_here": rscript is not None,
        "primary_pdf_sha256": sha256(pdf),
        "primary_png_sha256": sha256(png),
    }
    (qa / "Figure2_version_sync_summary_v02.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    # Manifest over all current files except manifest itself to avoid recursion.
    manifest_path = provenance / "Figure2_file_manifest_v02.tsv"
    files = sorted(p for p in base.rglob("*") if p.is_file() and p != manifest_path and "__pycache__" not in p.parts)
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["relative_path", "bytes", "sha256"])
        for p in files:
            writer.writerow([p.relative_to(base).as_posix(), p.stat().st_size, sha256(p)])

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    if errors:
        print("FAILED ERROR CHECKS:")
        for r in errors:
            print(f"- {r['check_id']}: {r['detail']}")
        return 1
    if warnings:
        print("NON-BLOCKING WARNINGS:")
        for r in warnings:
            print(f"- {r['check_id']}: {r['detail']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
