#!/usr/bin/env python3
"""Read-only integrity audit for the correction-aware 36 x 200-ns MD release."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path


TARGET_CHUNKS = 200
REQUIRED_CHUNK_FILES = (
    "chunk_complete_v01.json",
    "end_checkpoint_v01.chk",
    "end_state_v01.xml.gz",
    "full_system_1ns_v01.dcd",
    "online_metrics_10ps_v01.tsv",
    "solute_50ps_v01.dcd",
)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def atomic_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(content, encoding="utf-8")
    os.replace(temporary, path)


def atomic_json(path: Path, payload: object) -> None:
    atomic_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def atomic_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError("refusing to write an empty audit table")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 36 or len({row["run_id"] for row in rows}) != 36:
        raise RuntimeError("hybrid manifest must contain 36 unique trajectories")
    if sorted(int(row["array_index"]) for row in rows) != list(range(36)):
        raise RuntimeError("hybrid manifest array indices must be exactly 0..35")
    return sorted(rows, key=lambda row: int(row["array_index"]))


def dcd_header_ok(path: Path) -> bool:
    try:
        with path.open("rb") as handle:
            header = handle.read(8)
        return len(header) == 8 and header[4:8] in {b"CORD", b"VELD"}
    except OSError:
        return False


def state_header_ok(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as handle:
            prefix = handle.read(4096)
        return b"<State" in prefix or b"<state" in prefix
    except (OSError, EOFError):
        return False


def inspect_metrics(path: Path, run_id: str, chunk_index: int) -> tuple[int, int]:
    problems = 0
    rows = 0
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        numeric_fields = [field for field in (reader.fieldnames or []) if field.endswith("_A")]
        for local_index, row in enumerate(reader, start=1):
            rows += 1
            expected_ps = (chunk_index - 1) * 1000.0 + local_index * 10.0
            try:
                identity_ok = (
                    row["run_id"] == run_id
                    and int(row["chunk_index"]) == chunk_index
                    and abs(float(row["production_time_ps"]) - expected_ps) <= 1e-6
                )
            except (KeyError, TypeError, ValueError):
                identity_ok = False
            if not identity_ok:
                problems += 1
            for field in numeric_fields:
                try:
                    if not math.isfinite(float(row[field])):
                        problems += 1
                except (KeyError, TypeError, ValueError):
                    problems += 1
    if rows != 100:
        problems += 1
    return rows, problems


def inspect_run(entry: dict[str, str], production_root: Path) -> dict[str, object]:
    run_id = entry["run_id"]
    run_dir = production_root / run_id
    issues: list[str] = []
    if not run_dir.exists():
        issues.append("run_directory_missing")
        return {
            "array_index": int(entry["array_index"]),
            "run_id": run_id,
            "receptor_id": entry["receptor_id"],
            "pose_id": entry["pose_id"],
            "replicate": int(entry["replicate"]),
            "status": "FAIL",
            "complete_chunks": 0,
            "metric_rows": 0,
            "issues": ";".join(issues),
        }

    status_path = run_dir / "run_status_v01.json"
    status = json.loads(status_path.read_text(encoding="utf-8")) if status_path.exists() else {}
    if not (
        status.get("run_id") == run_id
        and status.get("status") == "TARGET_COMPLETE"
        and int(status.get("completed_chunks", -1)) == TARGET_CHUNKS
        and abs(float(status.get("completed_production_ns", -1)) - TARGET_CHUNKS) <= 1e-8
        and int(status.get("target_ns", -1)) == TARGET_CHUNKS
    ):
        issues.append("run_status_not_target_complete_200ns")

    chunks_root = run_dir / "chunks"
    chunk_dirs = sorted(
        path for path in chunks_root.glob("chunk_[0-9][0-9][0-9][0-9]") if path.is_dir()
    )
    complete_indices: list[int] = []
    metric_rows = 0
    metric_problems = 0
    dcd_header_problems = 0
    state_header_problems = 0
    marker_problems = 0
    missing_files = 0
    zero_byte_files = 0
    partial_chunks: list[int] = []

    for chunk_dir in chunk_dirs:
        chunk_index = int(chunk_dir.name.split("_")[1])
        marker_path = chunk_dir / "chunk_complete_v01.json"
        if not marker_path.exists():
            partial_chunks.append(chunk_index)
            continue
        complete_indices.append(chunk_index)
        for filename in REQUIRED_CHUNK_FILES:
            path = chunk_dir / filename
            if not path.exists():
                missing_files += 1
            elif path.stat().st_size == 0:
                zero_byte_files += 1
        try:
            marker = json.loads(marker_path.read_text(encoding="utf-8"))
            hashes = marker.get("artifact_sha256", {})
            if not (
                marker.get("run_id") == run_id
                and int(marker.get("chunk_index", -1)) == chunk_index
                and abs(float(marker.get("completed_production_ns", -1)) - chunk_index) <= 1e-8
                and all(
                    isinstance(hashes.get(filename), str)
                    and len(hashes[filename]) == 64
                    for filename in REQUIRED_CHUNK_FILES
                    if filename != "chunk_complete_v01.json"
                )
            ):
                marker_problems += 1
        except (OSError, TypeError, ValueError):
            marker_problems += 1
        for filename in ("solute_50ps_v01.dcd", "full_system_1ns_v01.dcd"):
            path = chunk_dir / filename
            if path.exists() and not dcd_header_ok(path):
                dcd_header_problems += 1
        state_path = chunk_dir / "end_state_v01.xml.gz"
        if state_path.exists() and not state_header_ok(state_path):
            state_header_problems += 1
        metrics_path = chunk_dir / "online_metrics_10ps_v01.tsv"
        if metrics_path.exists() and metrics_path.stat().st_size > 0:
            rows, problems = inspect_metrics(metrics_path, run_id, chunk_index)
            metric_rows += rows
            metric_problems += problems

    if complete_indices != list(range(1, TARGET_CHUNKS + 1)):
        issues.append("complete_chunk_sequence_not_1_to_200")
    if partial_chunks:
        issues.append("partial_chunk_directories_present")
    if missing_files:
        issues.append("required_chunk_files_missing")
    if zero_byte_files:
        issues.append("zero_byte_chunk_files")
    if marker_problems:
        issues.append("chunk_marker_identity_or_hash_record_problem")
    if dcd_header_problems:
        issues.append("DCD_header_problem")
    if state_header_problems:
        issues.append("state_XML_header_problem")
    if metric_rows != TARGET_CHUNKS * 100 or metric_problems:
        issues.append("online_metric_integrity_problem")

    return {
        "array_index": int(entry["array_index"]),
        "run_id": run_id,
        "receptor_id": entry["receptor_id"],
        "pose_id": entry["pose_id"],
        "replicate": int(entry["replicate"]),
        "status": "PASS" if not issues else "FAIL",
        "complete_chunks": len(complete_indices),
        "metric_rows": metric_rows,
        "partial_chunks": ",".join(map(str, partial_chunks)),
        "missing_required_files": missing_files,
        "zero_byte_required_files": zero_byte_files,
        "marker_problems": marker_problems,
        "DCD_header_problems": dcd_header_problems,
        "state_header_problems": state_header_problems,
        "metric_problems": metric_problems,
        "issues": ";".join(issues),
        "resolved_run_directory": str(run_dir.resolve()),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--production-root", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--require-all", action="store_true")
    args = parser.parse_args()

    rows = [inspect_run(entry, args.production_root) for entry in read_manifest(args.manifest)]
    passing = sum(row["status"] == "PASS" for row in rows)
    result = {
        "schema_version": "formal-MD-200ns-completion-audit-v01",
        "timestamp_utc": utc_now(),
        "registered_trajectories": 36,
        "passing_trajectories": passing,
        "failed_or_incomplete_trajectories": [
            row["run_id"] for row in rows if row["status"] != "PASS"
        ],
        "verified_complete_chunks": sum(int(row["complete_chunks"]) for row in rows),
        "verified_online_metric_rows": sum(int(row["metric_rows"]) for row in rows),
        "decision": "PASS_36_OF_36" if passing == 36 else f"INCOMPLETE_{passing}_OF_36",
        "runs": rows,
    }
    atomic_json(args.output_json, result)
    atomic_tsv(args.output_tsv, rows)
    print(
        json.dumps(
            {
                "decision": result["decision"],
                "passing": passing,
                "incomplete": result["failed_or_incomplete_trajectories"],
                "verified_complete_chunks": result["verified_complete_chunks"],
            },
            sort_keys=True,
        )
    )
    if args.require_all and passing != 36:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
