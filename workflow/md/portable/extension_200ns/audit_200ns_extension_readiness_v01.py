#!/usr/bin/env python3
"""Fail-closed readiness audit for the registered 100-to-200 ns extension."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path


PROJECT_ROOT = os.environ.get("MBMCR_PROJECT_ROOT")
if not PROJECT_ROOT:
    raise RuntimeError("Set MBMCR_PROJECT_ROOT to the formal MD project root")
ROOT = Path(PROJECT_ROOT).expanduser().resolve()
MD = ROOT / "06_MD_refinement"
EXT = MD / "200ns_extension_v01"
ORIGINAL_MANIFEST = (
    MD / "source_data/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv"
)
CORRECTED_ROOT = MD / "REP04_table11_correction_v01"
CORRECTED_MANIFEST = CORRECTED_ROOT / "source_data/REP04_table11_formal_manifest_v01.tsv"
ORIGINAL_RESULTS = MD / "formal_production_GAFF2_QMfit_v02/results"
CORRECTED_RESULTS = CORRECTED_ROOT / "results/formal_production_100ns_v01"
HYBRID_AUDIT = (
    CORRECTED_ROOT
    / "results/formal_DCD_analysis_REP04_corrected_hybrid_v02/aggregate_v02"
    / "formal_MD_analysis_audit_v01.json"
)
PREFLIGHT = MD / "dual_F430_pose_family_formal_production_GAFF2_QMfit_preflight_v02.json"
ORIGINAL_RUNNER = ROOT / "scripts/run_dual_pose_formal_production_GAFF2_v02.py"
CORRECTED_RUNNER = ROOT / "scripts/run_REP04_table11_corrected_production_v01.py"
RESUME_WRAPPER = EXT / "run_200ns_extension_resume_safe_v01.py"
OUTPUT = EXT / "extension_readiness_audit_v01.json"

EXPECTED_INDICES = set(range(36))
CORRECTED_INDICES = set(range(18, 24))
EXPECTED_CORRECTED_RECEPTOR_SHA256 = (
    "8059765c5ecd90facd47768e0eea0c6ec4d7f562126b555d2a0c12ce8dabaad2"
)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path: Path) -> dict[str, object]:
    return json.loads(path.read_text(encoding="utf-8"))


def read_manifest(path: Path) -> dict[int, dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {int(row["array_index"]): row for row in rows}


def atomic_write_json(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def audit_run(index: int, row: dict[str, str], run_dir: Path, source: str) -> dict[str, object]:
    issues: list[str] = []
    status_path = run_dir / "run_status_v01.json"
    build_path = run_dir / "build/build_complete_v01.json"
    chunks_dir = run_dir / "chunks"
    status: dict[str, object] = {}

    if not status_path.is_file():
        issues.append("missing run_status_v01.json")
    else:
        status = read_json(status_path)
        if status.get("run_id") != row["run_id"]:
            issues.append("run-status identity mismatch")
        if float(status.get("completed_production_ns", -1)) < 100.0:
            issues.append("completed production is below 100 ns")
        if status.get("status") != "TARGET_COMPLETE":
            issues.append(f"unexpected run status: {status.get('status')!r}")

    if not build_path.is_file():
        issues.append("missing build_complete_v01.json")

    complete_paths = sorted(chunks_dir.glob("chunk_*/chunk_complete_v01.json"))
    chunk_indices: list[int] = []
    for path in complete_paths:
        try:
            chunk_indices.append(int(read_json(path)["chunk_index"]))
        except (KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
            issues.append(f"invalid chunk record {path}: {exc}")
    if chunk_indices != list(range(1, len(chunk_indices) + 1)):
        issues.append("completed chunks are not contiguous from chunk 1")
    if len(chunk_indices) < 100:
        issues.append(f"only {len(chunk_indices)} complete chunks")

    checkpoint = chunks_dir / "chunk_0100/end_checkpoint_v01.chk"
    chunk_record_path = chunks_dir / "chunk_0100/chunk_complete_v01.json"
    checkpoint_hash = None
    checkpoint_bytes = None
    if not checkpoint.is_file() or checkpoint.stat().st_size == 0:
        issues.append("missing or empty 100 ns checkpoint")
    else:
        checkpoint_hash = sha256(checkpoint)
        checkpoint_bytes = checkpoint.stat().st_size

    if not chunk_record_path.is_file():
        issues.append("missing 100 ns chunk completion record")
    else:
        chunk_record = read_json(chunk_record_path)
        expected_hash = chunk_record.get("artifact_sha256", {}).get("end_checkpoint_v01.chk")
        if checkpoint_hash and expected_hash != checkpoint_hash:
            issues.append("100 ns checkpoint hash differs from chunk completion record")

    if int(row["minimum_production_ns"]) != 100:
        issues.append("registered minimum is not 100 ns")
    if int(row["extension_target_ns"]) != 200:
        issues.append("registered extension target is not 200 ns")
    if source == "corrected_REP04":
        if row["receptor_sha256"] != EXPECTED_CORRECTED_RECEPTOR_SHA256:
            issues.append("corrected REP04 receptor hash is not the frozen table-11 hash")
        if row.get("receptor_correction_id") != "REP04_TABLE11_FALSE_FUSION_V01":
            issues.append("REP04 correction identifier mismatch")

    return {
        "array_index": index,
        "run_id": row["run_id"],
        "receptor_id": row["receptor_id"],
        "pose_id": row["pose_id"],
        "replicate": int(row["replicate"]),
        "source": source,
        "run_dir": str(run_dir),
        "receptor_sha256": row["receptor_sha256"],
        "completed_chunks_before_launch": len(chunk_indices),
        "completed_ns_before_launch": float(status.get("completed_production_ns", -1)),
        "source_checkpoint": str(checkpoint),
        "source_checkpoint_bytes": checkpoint_bytes,
        "source_checkpoint_sha256": checkpoint_hash,
        "ready": not issues,
        "issues": issues,
    }


def main() -> int:
    global_issues: list[str] = []
    required = [
        ORIGINAL_MANIFEST,
        CORRECTED_MANIFEST,
        HYBRID_AUDIT,
        PREFLIGHT,
        ORIGINAL_RUNNER,
        CORRECTED_RUNNER,
        RESUME_WRAPPER,
    ]
    for path in required:
        if not path.is_file() or path.stat().st_size == 0:
            global_issues.append(f"missing required artifact: {path}")

    if global_issues:
        payload = {
            "schema_version": "formal-MD-200ns-extension-readiness-v01",
            "timestamp_utc": utc_now(),
            "status": "FAIL",
            "decision": "BLOCKED",
            "global_issues": global_issues,
            "runs": [],
        }
        atomic_write_json(OUTPUT, payload)
        print(json.dumps(payload, indent=2))
        return 1

    original = read_manifest(ORIGINAL_MANIFEST)
    corrected = read_manifest(CORRECTED_MANIFEST)
    if set(original) != EXPECTED_INDICES:
        global_issues.append("original manifest does not contain exactly array indices 0-35")
    if set(corrected) != CORRECTED_INDICES:
        global_issues.append("corrected REP04 manifest does not contain exactly indices 18-23")

    preflight = read_json(PREFLIGHT)
    if preflight.get("decision") != "GO":
        global_issues.append(f"formal production preflight is {preflight.get('decision')!r}")

    hybrid = read_json(HYBRID_AUDIT)
    hybrid_checks = {
        "release_status_final_36_of_36": hybrid.get("release_status") == "FINAL_36_OF_36",
        "verified_completed_trajectories_36": hybrid.get("verified_completed_trajectories") == 36,
        "verified_source_DCD_chunks_3600": hybrid.get("verified_source_DCD_chunks") == 3600,
        "all_completed_F430_QA_pass": hybrid.get("all_completed_F430_QA_pass") is True,
        "production_source_DCD_hash_verification_pass": (
            hybrid.get("production_source_DCD_hash_verification_pass") is True
        ),
        "extension_decision_registered": (
            hybrid.get("extension_decision") == "EXTEND_ALL_36_TRAJECTORIES_TO_200_NS"
        ),
    }
    if not all(hybrid_checks.values()):
        global_issues.append("corrected hybrid 100 ns release audit is not fully passing")

    runs: list[dict[str, object]] = []
    if set(original) == EXPECTED_INDICES and set(corrected) == CORRECTED_INDICES:
        for index in range(36):
            if index in CORRECTED_INDICES:
                row = corrected[index]
                run_dir = CORRECTED_RESULTS / row["run_id"]
                source = "corrected_REP04"
            else:
                row = original[index]
                run_dir = ORIGINAL_RESULTS / row["run_id"]
                source = "original_valid_receptor"
            runs.append(audit_run(index, row, run_dir, source))

    ready_count = sum(bool(run["ready"]) for run in runs)
    checkpoint_hashes = [run.get("source_checkpoint_sha256") for run in runs]
    if len(set(checkpoint_hashes)) != len(checkpoint_hashes):
        global_issues.append("100 ns source checkpoints are not all hash-distinct")
    decision = "GO" if not global_issues and ready_count == 36 else "BLOCKED"
    payload = {
        "schema_version": "formal-MD-200ns-extension-readiness-v01",
        "timestamp_utc": utc_now(),
        "status": "PASS" if decision == "GO" else "FAIL",
        "decision": decision,
        "scope": "six corrected MCR states x two registered 3-NOP poses x three replicates",
        "continuation_interval_ns": [100, 200],
        "registered_trajectory_count": 36,
        "ready_trajectory_count": ready_count,
        "corrected_REP04_trajectory_count": sum(
            run["source"] == "corrected_REP04" for run in runs
        ),
        "hybrid_100ns_audit": str(HYBRID_AUDIT),
        "hybrid_100ns_audit_sha256": sha256(HYBRID_AUDIT),
        "hybrid_checks": hybrid_checks,
        "global_issues": global_issues,
        "artifact_sha256": {
            "original_manifest": sha256(ORIGINAL_MANIFEST),
            "corrected_REP04_manifest": sha256(CORRECTED_MANIFEST),
            "formal_preflight": sha256(PREFLIGHT),
            "original_runner": sha256(ORIGINAL_RUNNER),
            "corrected_REP04_runner": sha256(CORRECTED_RUNNER),
            "resume_safe_wrapper": sha256(RESUME_WRAPPER),
        },
        "runs": runs,
        "claim_boundary": (
            "Readiness and launch provenance only; no 200 ns trajectory or biological result "
            "is implied until completion and correction-aware postprocessing pass."
        ),
    }
    atomic_write_json(OUTPUT, payload)
    print(
        f"{payload['status']}: {ready_count}/36 trajectories ready; "
        f"corrected REP04={payload['corrected_REP04_trajectory_count']}/6"
    )
    return 0 if decision == "GO" else 1


if __name__ == "__main__":
    sys.exit(main())
