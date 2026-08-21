#!/usr/bin/env python3
"""Audit the GitHub release candidate and write checksummed provenance."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "provenance/FILE_MANIFEST_SHA256.tsv"
REPORT = ROOT / "provenance/RELEASE_AUDIT.json"
MAX_GITHUB_BYTES = 95 * 1024 * 1024

TEXT_SUFFIXES = {
    ".cff",
    ".csv",
    ".json",
    ".md",
    ".pml",
    ".py",
    ".r",
    ".rb",
    ".sbatch",
    ".sh",
    ".tsv",
    ".txt",
    ".yaml",
    ".yml",
}
SKIP_PARTS = {".git", ".cache", "__pycache__"}
SKIP_PREFIXES = {
    ("analysis", "legacy_not_for_submission"),
    ("figures", "legacy_not_for_submission"),
    ("analysis", "supplementary", "01_submission_ready"),
    ("analysis", "supplementary", "03_single_panels"),
    ("analysis", "supplementary", "work"),
    ("workflow", "md", "scripts"),
    ("workflow", "md", "source_data"),
    ("workflow", "md", "extension_200ns"),
}
ABSOLUTE_HOST_PATH = re.compile(r"/(?:Users|home|public|scratch)/[^\s\t]+")
SECRET_ASSIGNMENT = re.compile(
    r"(?i)(?:password|passwd|api[_-]?key|access[_-]?token|secret)\s*[:=]\s*['\"][^'\"$<{]{6,}['\"]"
)
PRIVATE_KEY_MARKER = "-----BEGIN " + "PRIVATE KEY-----"


def sha256(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def iter_files() -> list[Path]:
    excluded = {MANIFEST.resolve(), REPORT.resolve()}

    # In a Git checkout, audit exactly the files that will be published. This
    # prevents ignored local logs or build products from entering the manifest.
    tracked = subprocess.run(
        ["git", "ls-files", "-z"],
        cwd=ROOT,
        check=False,
        capture_output=True,
    )
    if tracked.returncode == 0 and tracked.stdout:
        candidates = [
            ROOT / item.decode("utf-8", errors="surrogateescape")
            for item in tracked.stdout.split(b"\0")
            if item
        ]
    else:
        candidates = list(ROOT.rglob("*"))

    return sorted(
        path
        for path in candidates
        if path.is_file()
        and path.resolve() not in excluded
        and not any(part in SKIP_PARTS for part in path.relative_to(ROOT).parts)
        and not any(
            path.relative_to(ROOT).parts[: len(prefix)] == prefix
            for prefix in SKIP_PREFIXES
        )
    )


def role(path: Path) -> str:
    relative = path.relative_to(ROOT)
    if relative.parts[0] == "figures":
        return "publication_figure"
    if "source_data" in relative.parts or relative.parts[:2] == ("data", "metadata"):
        return "derived_source_data"
    if path.suffix.lower() in {".py", ".r", ".sh", ".sbatch"}:
        return "code"
    if relative.parts[0] in {"docs", "methods"} or path.suffix.lower() == ".md":
        return "documentation"
    if relative.parts[0] == "workflow":
        return "workflow_provenance"
    return "supporting_asset"


def portable_text_files() -> list[Path]:
    roots = {
        "analysis",
        "data",
        "docs",
        "envs",
        "figshare_genomes",
        "methods",
        "scripts",
        "workflow",
    }
    return sorted(
        path
        for path in iter_files()
        if path.suffix.lower() in TEXT_SUFFIXES
        and path.relative_to(ROOT).parts[0] in roots
    )


def main() -> int:
    checks: list[dict[str, object]] = []

    def record(check: str, passed: bool, detail: object, severity: str = "error") -> None:
        checks.append(
            {
                "check": check,
                "status": "PASS" if passed else ("WARN" if severity == "warning" else "FAIL"),
                "detail": detail,
            }
        )

    required = [
        "README.md",
        "README_CN.md",
        "LICENSE",
        "LICENSE_DATA.md",
        "CITATION.cff.template",
        "methods/Methods_Complete_EN_v01.md",
        "methods/Methods_parameter_registry_v01.tsv",
        "figshare_genomes/build_figshare_genome_release.py",
        "provenance/ACTIVE_ASSET_REGISTRY.tsv",
    ]
    missing = [path for path in required if not (ROOT / path).is_file()]
    record("required_release_files", not missing, missing or "all present")

    expected_figures = [ROOT / f"figures/main/Figure{number:02d}.pdf" for number in range(1, 10)]
    absent_figures = [str(path.relative_to(ROOT)) for path in expected_figures if not path.is_file()]
    record("active_main_figure_pdfs", not absent_figures, absent_figures or "9/9 present")

    figure8_pdf = ROOT / "figures/main/Figure08.pdf"
    extended8_pdf = ROOT / "figures/extended_data/ExtendedData08.pdf"
    figure8_audit_path = (
        ROOT / "analysis/figures/Figure08/QA/Figure8_200ns_independent_audit_v01.json"
    )
    figure8_audit: dict[str, object] = {}
    if figure8_audit_path.is_file():
        figure8_audit = json.loads(figure8_audit_path.read_text(encoding="utf-8"))
    record(
        "corrected_200ns_figure8_release",
        figure8_pdf.is_file()
        and extended8_pdf.is_file()
        and figure8_audit.get("status") == "PASS"
        and figure8_audit.get("verified_trajectories") == 36
        and figure8_audit.get("verified_frames") == 144000
        and figure8_audit.get("convergence_decision")
        == "200NS_CONVERGENCE_NOT_ESTABLISHED",
        "Figure08 and ExtendedData08 present; independent 36 x 200-ns audit passed",
    )
    record(
        "legacy_figure8_excluded",
        not (ROOT / "analysis/legacy_not_for_submission").exists()
        and not (ROOT / "figures/legacy_not_for_submission").exists(),
        "pre-correction 100-ns Figure 8 is absent from the public repository",
    )

    figure7_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in (ROOT / "analysis/figures/Figure07/source_data").glob("*.tsv")
    )
    record(
        "figure7_REP04_display_label",
        "mcrDG-fusion MCRII" not in figure7_text
        and "HAP0127 dual-background MCRII" in figure7_text,
        "corrected HAP0127 dual-background label present",
    )
    figure6_state = (ROOT / "analysis/figures/Figure06/source_data/Figure6a_state_metrics_v04.tsv").read_text(
        encoding="utf-8"
    )
    record(
        "figure6_REP04_state",
        "REP04\tHAP0127 dual-background MCRII" in figure6_state,
        "corrected static state table",
    )

    files = iter_files()
    oversized = [
        {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size}
        for path in files
        if path.stat().st_size > MAX_GITHUB_BYTES
    ]
    record("github_file_size_limit", not oversized, oversized or "no file exceeds 95 MiB")

    forbidden_raw = [
        str(path.relative_to(ROOT))
        for path in files
        if path.suffix.lower() in {".dcd", ".chk", ".checkpoint"}
    ]
    record("raw_MD_files_excluded", not forbidden_raw, forbidden_raw or "none present")

    symlinks = [str(path.relative_to(ROOT)) for path in ROOT.rglob("*") if path.is_symlink()]
    record("repository_has_no_symlinks", not symlinks, symlinks or "none present")

    absolute_hits: list[dict[str, object]] = []
    for path in portable_text_files():
        text = path.read_text(encoding="utf-8", errors="replace")
        for line_number, line in enumerate(text.splitlines(), start=1):
            if ABSOLUTE_HOST_PATH.search(line):
                absolute_hits.append(
                    {"path": str(path.relative_to(ROOT)), "line": line_number}
                )
                break
    record("portable_assets_have_no_host_paths", not absolute_hits, absolute_hits)

    secret_hits: list[dict[str, object]] = []
    for path in files:
        if path.suffix.lower() not in TEXT_SUFFIXES:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        if SECRET_ASSIGNMENT.search(text) or PRIVATE_KEY_MARKER in text:
            secret_hits.append({"path": str(path.relative_to(ROOT))})
    record("credential_scan", not secret_hits, secret_hits or "no assignments or private keys detected")

    pending = ROOT / "provenance/PENDING_FIELDS.tsv"
    if pending.is_file():
        with pending.open(encoding="utf-8", newline="") as handle:
            pending_rows = sum(
                row.get("status") == "PENDING"
                for row in csv.DictReader(handle, delimiter="\t")
            )
    else:
        pending_rows = 0
    record(
        "submission_metadata_pending",
        pending_rows == 0,
        f"{pending_rows} fields remain before public publication",
        severity="warning",
    )

    rows = [
        {
            "relative_path": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
            "role": role(path),
        }
        for path in files
    ]
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["relative_path", "bytes", "sha256", "role"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    failures = [row for row in checks if row["status"] == "FAIL"]
    warnings = [row for row in checks if row["status"] == "WARN"]
    report = {
        "schema_version": "mb-mcr-github-release-audit-v01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "decision": "PASS_RELEASE_CANDIDATE" if not failures else "FAIL",
        "file_count": len(files),
        "package_bytes": sum(path.stat().st_size for path in files),
        "failure_count": len(failures),
        "warning_count": len(warnings),
        "checks": checks,
        "manifest": str(MANIFEST.relative_to(ROOT)),
    }
    REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
