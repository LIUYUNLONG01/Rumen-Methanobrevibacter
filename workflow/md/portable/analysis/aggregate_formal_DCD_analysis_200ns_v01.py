#!/usr/bin/env python3
"""Audit and aggregate correction-aware formal 200-ns MD analyses."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np


PRIMARY_WINDOW = (20.0, 200.0)
EXTENSION_WINDOW = (100.0, 200.0)
ORIGINAL_WINDOW = (20.0, 100.0)
FINAL_HALF_WINDOW = EXTENSION_WINDOW
BLOCK_A = (160.0, 180.0)
BLOCK_B = (180.0, 200.0)
WITHIN_THRESHOLDS = {
    "ligand_RMSD_median_difference_A": 0.75,
    "target_O_Ni_median_difference_A": 0.75,
    "pose_occupancy_difference": 0.20,
}
BETWEEN_THRESHOLDS = {
    "ligand_RMSD_replicate_median_range_A": 2.0,
    "target_O_Ni_replicate_median_range_A": 2.0,
    "pose_occupancy_replicate_range": 0.35,
}
F430_GATE = 0.99


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(content, encoding="utf-8")
    os.replace(temporary, path)


def atomic_json(path: Path, payload: dict[str, object]) -> None:
    atomic_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def atomic_tsv(path: Path, rows: list[dict[str, object]], fields: list[str] | None = None) -> None:
    if fields is None:
        if not rows:
            raise RuntimeError(f"cannot infer fields for empty TSV: {path}")
        fields = list(rows[0])
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_manifest(path: Path) -> list[dict[str, str]]:
    rows = read_tsv(path)
    if len(rows) != 36 or len({row["run_id"] for row in rows}) != 36:
        raise RuntimeError("formal manifest must contain 36 unique trajectories")
    if any(row["analysis_inclusion"] != "INCLUDE_ALL_PREREGISTERED_RUNS" for row in rows):
        raise RuntimeError("selective trajectory exclusion is not authorized")
    return sorted(rows, key=lambda row: int(row["array_index"]))


def number(value: str) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise RuntimeError(f"non-finite numeric value: {value!r}")
    return result


def truth(value: str) -> bool:
    if value == "True":
        return True
    if value == "False":
        return False
    raise RuntimeError(f"unexpected boolean encoding: {value!r}")


def median(values: list[float]) -> float:
    if not values:
        raise RuntimeError("median requested for an empty sample")
    return float(np.median(np.asarray(values, dtype=float)))


def quantile(values: list[float], q: float) -> float:
    if not values:
        raise RuntimeError("quantile requested for an empty sample")
    return float(np.quantile(np.asarray(values, dtype=float), q))


def mean(values: list[float]) -> float:
    if not values:
        raise RuntimeError("mean requested for an empty sample")
    return float(statistics.fmean(values))


def sample_sd(values: list[float]) -> float:
    return float(statistics.stdev(values)) if len(values) > 1 else 0.0


def selected(rows: list[dict[str, str]], start: float, end: float, end_inclusive: bool = True) -> list[dict[str, str]]:
    if end_inclusive:
        return [row for row in rows if start <= number(row["time_ns"]) <= end]
    return [row for row in rows if start <= number(row["time_ns"]) < end]


def right_closed_block(rows: list[dict[str, str]], start: float, end: float) -> list[dict[str, str]]:
    return [row for row in rows if start < number(row["time_ns"]) <= end]


def vector(rows: list[dict[str, str]], field: str) -> list[float]:
    return [number(row[field]) for row in rows]


def occupancy(rows: list[dict[str, str]], field: str) -> float:
    return mean([1.0 if truth(row[field]) else 0.0 for row in rows])


def minmax(values: list[float]) -> float:
    return max(values) - min(values)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--analysis-root", required=True, type=Path)
    parser.add_argument("--protocol", required=True, type=Path)
    parser.add_argument("--per-run-script", required=True, type=Path)
    parser.add_argument("--homology-map", required=True, type=Path)
    parser.add_argument("--aligned-dcd-audit", type=Path)
    parser.add_argument("--completion-audit", type=Path)
    parser.add_argument("--r1-remediation-audit", type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--require-all", action="store_true")
    return parser.parse_args()


def verify_run(run_dir: Path, run_id: str) -> tuple[dict[str, object], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, str]]:
    marker_path = run_dir / "analysis_complete_200ns_v01.json"
    summary_path = run_dir / "trajectory_summary_200ns_v01.json"
    frame_path = run_dir / "frame_metrics_50ps_200ns_v01.tsv"
    contact_path = run_dir / "residue_contact_occupancy_200ns_v01.tsv"
    provenance_path = run_dir / "source_DCD_provenance_200ns_v01.tsv"
    for path in (marker_path, summary_path, frame_path, contact_path, provenance_path):
        if not path.exists() or path.stat().st_size == 0:
            raise RuntimeError(f"{run_id}: missing required artifact {path.name}")
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if (
        marker.get("run_id") != run_id
        or marker.get("status") != "FORMAL_DCD_200NS_ANALYSIS_COMPLETE"
    ):
        raise RuntimeError(f"{run_id}: invalid completion marker")
    for name, expected in marker.get("artifact_sha256", {}).items():
        artifact = run_dir / name
        observed = sha256(artifact) if artifact.exists() else None
        if observed != expected:
            raise RuntimeError(f"{run_id}: SHA256 mismatch for {name}")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    frames = read_tsv(frame_path)
    contacts = read_tsv(contact_path)
    provenance = read_tsv(provenance_path)
    if summary.get("frame_count") != 4000 or len(frames) != 4000:
        raise RuntimeError(f"{run_id}: expected exactly 4000 formal frames")
    if (
        len(provenance) != 200
        or [int(row["chunk_index"]) for row in provenance] != list(range(1, 201))
        or any(row["run_id"] != run_id for row in provenance)
        or any(row["production_marker_DCD_hash_match"] != "True" for row in provenance)
        or summary.get("source_DCD_chunk_hash_verification_pass") is not True
        or marker.get("source_DCD_chunk_hash_verification_pass") is not True
    ):
        raise RuntimeError(f"{run_id}: source DCD provenance verification failed")
    times = vector(frames, "time_ns")
    expected_times = np.arange(1, 4001, dtype=float) * 0.05
    if not np.allclose(times, expected_times, rtol=0.0, atol=1e-9):
        raise RuntimeError(f"{run_id}: non-contiguous 50-ps time axis")
    numeric_columns = [field for field in frames[0] if field.endswith("_A")]
    for field in numeric_columns:
        vector(frames, field)
    if summary.get("transformations") != [
        "make_molecules_whole",
        "continuous_molecule_unwrap",
        "reference_complex_assembly",
        "protein_backbone_Kabsch_alignment",
        "site1_F430_local_ligand_alignment",
    ]:
        raise RuntimeError(f"{run_id}: transformation registry mismatch")
    artifact_hashes = {
        "analysis_complete_200ns_v01.json": sha256(marker_path),
        "trajectory_summary_200ns_v01.json": sha256(summary_path),
        "frame_metrics_50ps_200ns_v01.tsv": sha256(frame_path),
        "residue_contact_occupancy_200ns_v01.tsv": sha256(contact_path),
        "source_DCD_provenance_200ns_v01.tsv": sha256(provenance_path),
    }
    return summary, frames, contacts, provenance, artifact_hashes


def main() -> int:
    args = parse_args()
    manifest = read_manifest(args.manifest)
    manifest_hash = sha256(args.manifest)
    protocol_hash = sha256(args.protocol)
    per_run_script_hash = sha256(args.per_run_script)
    homology_map_hash = sha256(args.homology_map)
    external_audits: dict[str, object] = {}
    if args.aligned_dcd_audit is not None and args.aligned_dcd_audit.exists():
        aligned_audit = json.loads(args.aligned_dcd_audit.read_text(encoding="utf-8"))
        external_audits["aligned_DCD"] = {
            "path": str(args.aligned_dcd_audit.resolve()),
            "sha256": sha256(args.aligned_dcd_audit),
            "verified_aligned_DCDs": aligned_audit.get("verified_aligned_DCDs"),
            "verified_source_DCD_chunks": aligned_audit.get("verified_source_DCD_chunks"),
            "production_source_DCD_hash_verification_pass": aligned_audit.get("production_source_DCD_hash_verification_pass"),
            "all_aligned_DCD_frames_scanned": aligned_audit.get("all_aligned_DCD_frames_scanned"),
            "all_verified_pass": aligned_audit.get("all_verified_pass"),
            "missing_aligned_DCDs": aligned_audit.get("missing_aligned_DCDs"),
        }
    if args.completion_audit is not None and args.completion_audit.exists():
        completion_audit = json.loads(args.completion_audit.read_text(encoding="utf-8"))
        external_audits["production_200ns"] = {
            "path": str(args.completion_audit.resolve()),
            "sha256": sha256(args.completion_audit),
            "decision": completion_audit.get("decision"),
            "passing_trajectories": completion_audit.get("passing_trajectories"),
            "verified_complete_chunks": completion_audit.get("verified_complete_chunks"),
            "failed_or_incomplete_trajectories": completion_audit.get(
                "failed_or_incomplete_trajectories"
            ),
        }
    if args.r1_remediation_audit is not None and args.r1_remediation_audit.exists():
        r1_audit = json.loads(args.r1_remediation_audit.read_text(encoding="utf-8"))
        external_audits["REP02_NITRATE_R1_remediation"] = {
            "path": str(args.r1_remediation_audit.resolve()),
            "sha256": sha256(args.r1_remediation_audit),
            "status": r1_audit.get("status"),
            "completed_production_ns": r1_audit.get("completed_production_ns"),
            "chunk_count": r1_audit.get("chunk_count"),
        }
    if args.require_all:
        aligned = external_audits.get("aligned_DCD", {})
        if not (
            aligned.get("all_verified_pass") is True
            and aligned.get("verified_aligned_DCDs") == 36
            and aligned.get("verified_source_DCD_chunks") == 7200
            and aligned.get("production_source_DCD_hash_verification_pass") is True
            and aligned.get("all_aligned_DCD_frames_scanned") is True
            and aligned.get("missing_aligned_DCDs") == []
        ):
            raise RuntimeError("final release requires a passing 36-DCD independent audit")
        completion = external_audits.get("production_200ns", {})
        if not (
            completion.get("decision") == "PASS_36_OF_36"
            and completion.get("passing_trajectories") == 36
            and completion.get("verified_complete_chunks") == 7200
            and completion.get("failed_or_incomplete_trajectories") == []
        ):
            raise RuntimeError("final release requires a passing 36 x 200-ns completion audit")
    trajectory_rows: list[dict[str, object]] = []
    f430_rows: list[dict[str, object]] = []
    all_contact_rows: list[dict[str, str]] = []
    homolog_rows: list[dict[str, object]] = []
    source_dcd_rows: list[dict[str, str]] = []
    per_run_frames: dict[str, list[dict[str, str]]] = {}
    summaries: dict[str, dict[str, object]] = {}
    artifact_hashes: dict[str, dict[str, str]] = {}
    missing: list[str] = []

    for entry in manifest:
        run_id = entry["run_id"]
        run_dir = args.analysis_root / "per_run" / run_id
        if not (run_dir / "analysis_complete_200ns_v01.json").exists():
            missing.append(run_id)
            continue
        summary, frames, contacts, provenance, hashes = verify_run(run_dir, run_id)
        identity = {
            "run_index": int(entry["array_index"]),
            "receptor_id": entry["receptor_id"],
            "pose_id": entry["pose_id"],
            "replicate": int(entry["replicate"]),
            "manifest_sha256": manifest_hash,
            "protocol_sha256": protocol_hash,
            "analysis_script_sha256": per_run_script_hash,
            "homology_map_sha256": homology_map_hash,
        }
        if any(summary.get(field) != expected for field, expected in identity.items()):
            raise RuntimeError(f"{run_id}: manifest/protocol identity mismatch")
        summaries[run_id] = summary
        per_run_frames[run_id] = frames
        artifact_hashes[run_id] = hashes
        source_dcd_rows.extend(provenance)
        all_contact_rows.extend(contacts)
        primary = selected(frames, *PRIMARY_WINDOW)
        extension = selected(frames, *EXTENSION_WINDOW)
        original = selected(frames, *ORIGINAL_WINDOW)
        final_half = selected(frames, *FINAL_HALF_WINDOW)
        block_a = right_closed_block(frames, *BLOCK_A)
        block_b = right_closed_block(frames, *BLOCK_B)
        if len(block_a) != 400 or len(block_b) != 400:
            raise RuntimeError(f"{run_id}: convergence blocks must each contain 400 frames")
        ligand_field = "ligand_heavy_RMSD_site1_F430_aligned_A"
        oni_field = "registered_target_O_to_site1_Ni_A"
        pose_field = "pose_retained_primary_4A_5A"
        within_values = {
            "ligand_RMSD_median_difference_A": abs(median(vector(block_b, ligand_field)) - median(vector(block_a, ligand_field))),
            "target_O_Ni_median_difference_A": abs(median(vector(block_b, oni_field)) - median(vector(block_a, oni_field))),
            "pose_occupancy_difference": abs(occupancy(block_b, pose_field) - occupancy(block_a, pose_field)),
        }
        within_pass = all(
            within_values[field] <= threshold
            for field, threshold in WITHIN_THRESHOLDS.items()
        )
        f430 = summary["F430_QA"]
        primary_ligand = vector(primary, ligand_field)
        primary_oni = vector(primary, oni_field)
        extension_ligand = vector(extension, ligand_field)
        extension_oni = vector(extension, oni_field)
        original_ligand = vector(original, ligand_field)
        original_oni = vector(original, oni_field)
        row: dict[str, object] = {
            "array_index": int(entry["array_index"]),
            "run_id": run_id,
            "receptor_id": entry["receptor_id"],
            "display_label": entry["display_label"],
            "pose_id": entry["pose_id"],
            "replicate": int(entry["replicate"]),
            "frame_count": len(frames),
            "time_end_ns": number(frames[-1]["time_ns"]),
            "primary_20_200ns_frame_count": len(primary),
            "primary_20_200ns_ligand_RMSD_median_A": median(primary_ligand),
            "primary_20_200ns_ligand_RMSD_Q1_A": quantile(primary_ligand, 0.25),
            "primary_20_200ns_ligand_RMSD_Q3_A": quantile(primary_ligand, 0.75),
            "primary_20_200ns_protein_backbone_RMSD_median_A": median(vector(primary, "protein_backbone_RMSD_A")),
            "primary_20_200ns_target_O_Ni_median_A": median(primary_oni),
            "primary_20_200ns_target_O_Ni_Q1_A": quantile(primary_oni, 0.25),
            "primary_20_200ns_target_O_Ni_Q3_A": quantile(primary_oni, 0.75),
            "primary_20_200ns_O3_Ni_median_A": median(vector(primary, "O3_to_site1_Ni_A")),
            "primary_20_200ns_O5_Ni_median_A": median(vector(primary, "O5_to_site1_Ni_A")),
            "primary_20_200ns_O7_Ni_median_A": median(vector(primary, "O7_to_site1_Ni_A")),
            "primary_20_200ns_O8_Ni_median_A": median(vector(primary, "O8_to_site1_Ni_A")),
            "primary_20_200ns_pose_retained_4A_5A_occupancy": occupancy(primary, pose_field),
            "primary_20_200ns_pose_retained_3A_5A_occupancy": occupancy(primary, "pose_retained_sensitivity_3A_5A"),
            "primary_20_200ns_pose_retained_4A_6A_occupancy": occupancy(primary, "pose_retained_sensitivity_4A_6A"),
            "primary_20_200ns_pose_retained_5A_8A_occupancy": occupancy(primary, "pose_retained_sensitivity_5A_8A"),
            "primary_20_200ns_pre_reactive_O_Ni_le_4A_occupancy": occupancy(primary, "pre_reactive_O_Ni_le_4A"),
            "extension_100_200ns_ligand_RMSD_median_A": median(extension_ligand),
            "extension_100_200ns_target_O_Ni_median_A": median(extension_oni),
            "extension_100_200ns_pose_retained_occupancy": occupancy(extension, pose_field),
            "extension_100_200ns_pre_reactive_occupancy": occupancy(extension, "pre_reactive_O_Ni_le_4A"),
            "original_20_100ns_ligand_RMSD_median_A": median(original_ligand),
            "original_20_100ns_target_O_Ni_median_A": median(original_oni),
            "original_20_100ns_pose_retained_occupancy": occupancy(original, pose_field),
            "original_20_100ns_pre_reactive_occupancy": occupancy(original, "pre_reactive_O_Ni_le_4A"),
            "extension_minus_original_ligand_RMSD_median_A": median(extension_ligand) - median(original_ligand),
            "extension_minus_original_target_O_Ni_median_A": median(extension_oni) - median(original_oni),
            "extension_minus_original_pose_retained_occupancy": occupancy(extension, pose_field) - occupancy(original, pose_field),
            "initialized_pose_loss_event_time_ns_all_production": summary.get("initialized_pose_loss_event_time_ns_all_production"),
            "initialized_pose_loss_event_observed_all_production": summary.get("initialized_pose_loss_event_observed_all_production"),
            "longest_continuous_pose_loss_ns_all_production": summary.get("longest_continuous_pose_loss_ns_all_production"),
            "final_half_100_200ns_ligand_RMSD_median_A": median(vector(final_half, ligand_field)),
            "final_half_100_200ns_target_O_Ni_median_A": median(vector(final_half, oni_field)),
            "final_half_100_200ns_pose_retained_occupancy": occupancy(final_half, pose_field),
            "block_160_180ns_ligand_RMSD_median_A": median(vector(block_a, ligand_field)),
            "block_180_200ns_ligand_RMSD_median_A": median(vector(block_b, ligand_field)),
            "within_ligand_RMSD_median_difference_A": within_values["ligand_RMSD_median_difference_A"],
            "block_160_180ns_target_O_Ni_median_A": median(vector(block_a, oni_field)),
            "block_180_200ns_target_O_Ni_median_A": median(vector(block_b, oni_field)),
            "within_target_O_Ni_median_difference_A": within_values["target_O_Ni_median_difference_A"],
            "block_160_180ns_pose_retained_occupancy": occupancy(block_a, pose_field),
            "block_180_200ns_pose_retained_occupancy": occupancy(block_b, pose_field),
            "within_pose_occupancy_difference": within_values["pose_occupancy_difference"],
            "within_trajectory_convergence_pass": within_pass,
            "dual_F430_joint_integrity_occupancy_all_frames": f430["joint_integrity_occupancy_all_frames"],
            "dual_F430_joint_integrity_occupancy_primary_20_200ns": f430["joint_integrity_occupancy_primary_20_200ns"],
            "F430_minimum_Ni_N_A": f430["minimum_Ni_N_A"],
            "F430_maximum_Ni_N_A": f430["maximum_Ni_N_A"],
            "F430_trajectory_gate_pass": f430["trajectory_gate_pass"],
        }
        trajectory_rows.append(row)
        for bond, bond_occupancy in f430["per_bond_occupancy_1p75_2p35"].items():
            f430_rows.append({
                "run_id": run_id,
                "receptor_id": entry["receptor_id"],
                "pose_id": entry["pose_id"],
                "replicate": int(entry["replicate"]),
                "bond": bond,
                "occupancy_1p75_2p35_A": bond_occupancy,
                "trajectory_joint_gate_pass": f430["trajectory_gate_pass"],
            })
        homolog_rows.extend(
            contact for contact in contacts if contact.get("homology_label", "")
        )

    if args.require_all and missing:
        raise RuntimeError("missing registered analyses: " + ", ".join(missing))
    if not trajectory_rows:
        raise RuntimeError("no completed formal trajectory analyses found")
    trajectory_rows.sort(key=lambda row: int(row["array_index"]))

    grouped: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for row in trajectory_rows:
        grouped[(str(row["receptor_id"]), str(row["pose_id"]))].append(row)
    cell_rows: list[dict[str, object]] = []
    for (receptor_id, pose_id), rows in sorted(grouped.items()):
        rows.sort(key=lambda row: int(row["replicate"]))
        ligand_values = [float(row["final_half_100_200ns_ligand_RMSD_median_A"]) for row in rows]
        oni_values = [float(row["final_half_100_200ns_target_O_Ni_median_A"]) for row in rows]
        pose_values = [float(row["final_half_100_200ns_pose_retained_occupancy"]) for row in rows]
        between = {
            "ligand_RMSD_replicate_median_range_A": minmax(ligand_values),
            "target_O_Ni_replicate_median_range_A": minmax(oni_values),
            "pose_occupancy_replicate_range": minmax(pose_values),
        }
        complete_cell = len(rows) == 3
        between_pass = complete_cell and all(
            between[field] <= threshold
            for field, threshold in BETWEEN_THRESHOLDS.items()
        )
        within_pass = complete_cell and all(bool(row["within_trajectory_convergence_pass"]) for row in rows)
        f430_pass = all(bool(row["F430_trajectory_gate_pass"]) for row in rows)
        cell_rows.append({
            "receptor_id": receptor_id,
            "display_label": rows[0]["display_label"],
            "pose_id": pose_id,
            "completed_replicates": len(rows),
            "replicates": ",".join(str(row["replicate"]) for row in rows),
            "primary_20_200ns_ligand_RMSD_replicate_mean_of_medians_A": mean([float(row["primary_20_200ns_ligand_RMSD_median_A"]) for row in rows]),
            "primary_20_200ns_ligand_RMSD_replicate_SD_of_medians_A": sample_sd([float(row["primary_20_200ns_ligand_RMSD_median_A"]) for row in rows]),
            "primary_20_200ns_target_O_Ni_replicate_mean_of_medians_A": mean([float(row["primary_20_200ns_target_O_Ni_median_A"]) for row in rows]),
            "primary_20_200ns_target_O_Ni_replicate_SD_of_medians_A": sample_sd([float(row["primary_20_200ns_target_O_Ni_median_A"]) for row in rows]),
            "primary_20_200ns_pose_retained_replicate_mean_occupancy": mean([float(row["primary_20_200ns_pose_retained_4A_5A_occupancy"]) for row in rows]),
            "primary_20_200ns_pose_retained_replicate_SD_occupancy": sample_sd([float(row["primary_20_200ns_pose_retained_4A_5A_occupancy"]) for row in rows]),
            "primary_20_200ns_pre_reactive_replicate_mean_occupancy": mean([float(row["primary_20_200ns_pre_reactive_O_Ni_le_4A_occupancy"]) for row in rows]),
            "extension_100_200ns_ligand_RMSD_replicate_mean_of_medians_A": mean([float(row["extension_100_200ns_ligand_RMSD_median_A"]) for row in rows]),
            "extension_100_200ns_target_O_Ni_replicate_mean_of_medians_A": mean([float(row["extension_100_200ns_target_O_Ni_median_A"]) for row in rows]),
            "extension_100_200ns_pose_retained_replicate_mean_occupancy": mean([float(row["extension_100_200ns_pose_retained_occupancy"]) for row in rows]),
            "original_20_100ns_ligand_RMSD_replicate_mean_of_medians_A": mean([float(row["original_20_100ns_ligand_RMSD_median_A"]) for row in rows]),
            "original_20_100ns_target_O_Ni_replicate_mean_of_medians_A": mean([float(row["original_20_100ns_target_O_Ni_median_A"]) for row in rows]),
            "original_20_100ns_pose_retained_replicate_mean_occupancy": mean([float(row["original_20_100ns_pose_retained_occupancy"]) for row in rows]),
            "final_half_ligand_RMSD_replicate_median_range_A": between["ligand_RMSD_replicate_median_range_A"],
            "final_half_target_O_Ni_replicate_median_range_A": between["target_O_Ni_replicate_median_range_A"],
            "final_half_pose_occupancy_replicate_range": between["pose_occupancy_replicate_range"],
            "all_within_trajectory_convergence_pass": within_pass,
            "between_replicate_convergence_pass": between_pass,
            "F430_all_replicates_pass": f430_pass,
            "cell_convergence_pass": complete_cell and within_pass and between_pass and f430_pass,
        })

    survival_rows: list[dict[str, object]] = []
    for (receptor_id, pose_id), rows in sorted(grouped.items()):
        events = [row["initialized_pose_loss_event_time_ns_all_production"] for row in rows]
        for time_ns in range(0, 201):
            cumulative_events = sum(event is not None and float(event) <= time_ns for event in events)
            survival_rows.append({
                "receptor_id": receptor_id,
                "display_label": rows[0]["display_label"],
                "pose_id": pose_id,
                "time_ns": time_ns,
                "registered_trajectories_in_cell": 3,
                "completed_trajectories_in_cell": len(rows),
                "cumulative_initialized_pose_loss_events": cumulative_events,
                "initialized_pose_survival_fraction_among_completed": (len(rows) - cumulative_events) / len(rows),
                "cell_complete_for_inference": len(rows) == 3,
            })

    homolog_cell_groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in homolog_rows:
        homolog_cell_groups[(row["receptor_id"], row["pose_id"], row["homology_label"])].append(row)
    homolog_cell_rows: list[dict[str, object]] = []
    for (receptor_id, pose_id, label), rows in sorted(homolog_cell_groups.items()):
        occ4 = [number(row["contact_occupancy_4A_primary_20_200ns"]) for row in rows]
        occ5 = [number(row["contact_occupancy_5A_primary_20_200ns"]) for row in rows]
        ext4 = [number(row["contact_occupancy_4A_extension_100_200ns"]) for row in rows]
        ext5 = [number(row["contact_occupancy_5A_extension_100_200ns"]) for row in rows]
        homolog_cell_rows.append({
            "receptor_id": receptor_id,
            "pose_id": pose_id,
            "homology_label": label,
            "completed_replicates": len(rows),
            "matched_residues": ";".join(sorted({f"{row['chain']}:{row['resname']}{row['resid']}" for row in rows})),
            "contact_4A_replicate_mean_occupancy": mean(occ4),
            "contact_4A_replicate_SD_occupancy": sample_sd(occ4),
            "contact_5A_replicate_mean_occupancy": mean(occ5),
            "contact_5A_replicate_SD_occupancy": sample_sd(occ5),
            "extension_100_200ns_contact_4A_replicate_mean_occupancy": mean(ext4),
            "extension_100_200ns_contact_4A_replicate_SD_occupancy": sample_sd(ext4),
            "extension_100_200ns_contact_5A_replicate_mean_occupancy": mean(ext5),
            "extension_100_200ns_contact_5A_replicate_SD_occupancy": sample_sd(ext5),
            "cell_complete_for_inference": len(rows) == 3,
        })

    residue_contact_cell_groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in all_contact_rows:
        residue_contact_cell_groups[
            (row["receptor_id"], row["pose_id"], row["chain"], row["resid"], row["resname"])
        ].append(row)
    residue_contact_cell_rows: list[dict[str, object]] = []
    for (receptor_id, pose_id, chain, resid, resname), rows in sorted(residue_contact_cell_groups.items()):
        occ4 = [number(row["contact_occupancy_4A_primary_20_200ns"]) for row in rows]
        occ5 = [number(row["contact_occupancy_5A_primary_20_200ns"]) for row in rows]
        ext4 = [number(row["contact_occupancy_4A_extension_100_200ns"]) for row in rows]
        ext5 = [number(row["contact_occupancy_5A_extension_100_200ns"]) for row in rows]
        residue_contact_cell_rows.append({
            "receptor_id": receptor_id,
            "pose_id": pose_id,
            "chain": chain,
            "resid": resid,
            "resname": resname,
            "homology_label": next((row["homology_label"] for row in rows if row["homology_label"]), ""),
            "completed_replicates": len(rows),
            "contact_4A_replicate_mean_occupancy": mean(occ4),
            "contact_4A_replicate_SD_occupancy": sample_sd(occ4),
            "contact_5A_replicate_mean_occupancy": mean(occ5),
            "contact_5A_replicate_SD_occupancy": sample_sd(occ5),
            "extension_100_200ns_contact_4A_replicate_mean_occupancy": mean(ext4),
            "extension_100_200ns_contact_4A_replicate_SD_occupancy": sample_sd(ext4),
            "extension_100_200ns_contact_5A_replicate_mean_occupancy": mean(ext5),
            "extension_100_200ns_contact_5A_replicate_SD_occupancy": sample_sd(ext5),
            "contact_observed_in_any_replicate_4A": any(value > 0.0 for value in occ4),
            "cell_complete_for_inference": len(rows) == 3,
        })

    complete_count = len(trajectory_rows)
    all_frame_rows = [
        frame
        for entry in manifest
        for frame in per_run_frames.get(entry["run_id"], [])
    ]
    if len(all_frame_rows) != complete_count * 4000:
        raise RuntimeError("aggregate frame table is incomplete or duplicated")
    f430_all_pass = all(bool(row["F430_trajectory_gate_pass"]) for row in trajectory_rows)
    if missing:
        convergence_decision = "BLOCKED_PENDING_MISSING_TRAJECTORY"
    elif not f430_all_pass:
        convergence_decision = "HOLD_REBUILD_F430_INTEGRITY_FAILURE"
    elif not all(bool(row["cell_convergence_pass"]) for row in cell_rows):
        convergence_decision = "200NS_CONVERGENCE_NOT_ESTABLISHED"
    else:
        convergence_decision = "200NS_CONVERGENCE_CRITERIA_PASS"

    args.output_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "formal_MD_frame_metrics_50ps_200ns_v01.tsv": all_frame_rows,
        "formal_MD_trajectory_summary_200ns_v01.tsv": trajectory_rows,
        "formal_MD_cell_summary_200ns_v01.tsv": cell_rows,
        "formal_MD_pose_survival_200ns_v01.tsv": survival_rows,
        "formal_MD_F430_QA_200ns_v01.tsv": f430_rows,
        "formal_MD_all_residue_contact_occupancy_200ns_v01.tsv": all_contact_rows,
        "formal_MD_residue_contact_cell_summary_200ns_v01.tsv": residue_contact_cell_rows,
        "formal_MD_homolog_contact_occupancy_200ns_v01.tsv": homolog_rows,
        "formal_MD_homolog_contact_cell_summary_200ns_v01.tsv": homolog_cell_rows,
        "formal_MD_source_DCD_provenance_200ns_v01.tsv": source_dcd_rows,
    }
    for name, rows in outputs.items():
        if rows:
            atomic_tsv(args.output_dir / name, rows)
        else:
            atomic_tsv(args.output_dir / name, [], fields=["no_registered_rows"])

    decision = {
        "schema_version": "formal-MD-200ns-convergence-decision-v01",
        "timestamp_utc": utc_now(),
        "registered_trajectories": 36,
        "completed_formal_analyses": complete_count,
        "missing_trajectories": missing,
        "within_thresholds": WITHIN_THRESHOLDS,
        "between_thresholds": BETWEEN_THRESHOLDS,
        "F430_joint_occupancy_gate": F430_GATE,
        "trajectories_passing_within_convergence": sum(bool(row["within_trajectory_convergence_pass"]) for row in trajectory_rows),
        "complete_receptor_pose_cells": sum(int(row["completed_replicates"]) == 3 for row in cell_rows),
        "cells_passing_all_convergence_gates": sum(bool(row["cell_convergence_pass"]) for row in cell_rows),
        "convergence_decision": convergence_decision,
        "within_trajectory_blocks_ns": [[160, 180], [180, 200]],
        "between_replicate_window_ns": [100, 200],
        "primary_analysis_window_ns": [20, 200],
        "extension_validation_window_ns": [100, 200],
        "original_comparison_window_ns": [20, 100],
        "claim_boundary": "Initialized-pose accommodation and survival, not affinity, physical off-rate, redox chemistry, bond cleavage or in-vivo efficacy.",
    }
    decision_path = args.output_dir / "formal_MD_200ns_convergence_decision_v01.json"
    atomic_json(decision_path, decision)

    lines = [
        "# Whole/unwrapped/aligned 正式 200 ns MD 汇总 v01",
        "",
        f"- 状态：`{'FINAL_36_OF_36' if not missing else f'INTERIM_{complete_count}_OF_36'}`",
        f"- 已核验轨迹：{complete_count}/36；帧数：{complete_count * 4000:,}。",
        f"- 缺失轨迹：{', '.join(missing) if missing else '无'}。",
        f"- F430 QA：{'全部通过' if f430_all_pass else '存在失败'}。",
        f"- 轨迹内收敛通过：{decision['trajectories_passing_within_convergence']}/{complete_count}。",
        f"- 完整受体–姿势单元：{decision['complete_receptor_pose_cells']}/12；全部收敛门控通过：{decision['cells_passing_all_convergence_gates']}/12。",
        f"- 200 ns 收敛判定：`{convergence_decision}`。",
        "",
        "所有距离、RMSD、接触和姿势生存均由 whole/unwrapped/aligned 轨迹重新计算；结论边界为初始姿势的动态容纳与生存，不解释为结合自由能或物理解离速率。",
    ]
    atomic_text(args.output_dir / "formal_MD_200ns_analysis_summary_CN_v01.md", "\n".join(lines) + "\n")

    generated_paths = [args.output_dir / name for name in outputs]
    generated_paths.extend([
        decision_path,
        args.output_dir / "formal_MD_200ns_analysis_summary_CN_v01.md",
    ])
    output_hashes = {path.name: sha256(path) for path in generated_paths}
    audit = {
        "schema_version": "formal-MD-200ns-analysis-audit-v01",
        "timestamp_utc": utc_now(),
        "release_status": "FINAL_36_OF_36" if not missing else f"INTERIM_{complete_count}_OF_36",
        "manifest": str(args.manifest.resolve()),
        "manifest_sha256": manifest_hash,
        "protocol": str(args.protocol.resolve()),
        "protocol_sha256": protocol_hash,
        "per_run_analysis_script": str(args.per_run_script.resolve()),
        "per_run_analysis_script_sha256": per_run_script_hash,
        "homology_map": str(args.homology_map.resolve()),
        "homology_map_sha256": homology_map_hash,
        "aggregate_script_sha256": sha256(Path(__file__).resolve()),
        "registered_trajectories": 36,
        "verified_completed_trajectories": complete_count,
        "verified_frame_count": complete_count * 4000,
        "verified_source_DCD_chunks": len(source_dcd_rows),
        "missing_trajectories": missing,
        "artifact_hash_verification_pass": True,
        "production_source_DCD_hash_verification_pass": len(source_dcd_rows) == complete_count * 200,
        "finite_metric_verification_pass": True,
        "contiguous_50ps_time_axis_verification_pass": True,
        "all_completed_F430_QA_pass": f430_all_pass,
        "transformations_verified_for_every_completed_trajectory": True,
        "per_run_artifact_sha256": artifact_hashes,
        "aggregate_artifact_sha256": output_hashes,
        "external_audits": external_audits,
        "convergence_decision": convergence_decision,
    }
    audit_path = args.output_dir / "formal_MD_200ns_analysis_audit_v01.json"
    atomic_json(audit_path, audit)
    print(json.dumps({
        "release_status": audit["release_status"],
        "completed": complete_count,
        "frames": complete_count * 4000,
        "F430_all_pass": f430_all_pass,
        "convergence_decision": convergence_decision,
        "output_dir": str(args.output_dir),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
