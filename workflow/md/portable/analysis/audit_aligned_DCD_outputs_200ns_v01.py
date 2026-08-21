#!/usr/bin/env python3
"""Independently audit persisted 200-ns whole/unwrapped/aligned DCD files."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import mdtraj as md
import numpy as np
from openmm import XmlSerializer, unit


SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import analyze_formal_DCD_whole_unwrapped_aligned_200ns_v01 as formal  # noqa: E402

EXPECTED_FRAMES = 4000
EXPECTED_CHUNKS = 200
ABSOLUTE_TOLERANCE_A = 0.01


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_json(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(temporary, path)


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 36 or len({row["run_id"] for row in rows}) != 36:
        raise RuntimeError("manifest must contain 36 unique runs")
    return sorted(rows, key=lambda row: int(row["array_index"]))


def metric_rows(path: Path) -> tuple[dict[str, str], dict[str, str], int]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        first = next(reader)
        last = first
        count = 1
        for row in reader:
            last = row
            count += 1
    return first, last, count


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def reference_positions(state_path: Path, topology_path: Path) -> tuple[md.Trajectory, np.ndarray]:
    reference, _ = formal.load_reference(topology_path, state_path)
    reference.make_molecules_whole(inplace=True)
    return reference, reference.xyz[0].copy()


def observed_metrics(frame_nm: np.ndarray, reference_nm: np.ndarray, groups: dict[str, object], pose_id: str) -> dict[str, float]:
    ligand_by_name = groups["ligand_by_name"]
    site1 = groups["f430"]["site1_H700"]
    ni_index = site1["by_name"]["NI"]
    target_indices = [
        ligand_by_name[name] for name in formal.POSE_TARGET_ATOMS[pose_id]
    ]
    result = {
        "ligand_heavy_RMSD_site1_F430_aligned_A": formal.aligned_rmsd_A(
            reference_nm[site1["heavy"]],
            frame_nm[site1["heavy"]],
            reference_nm[groups["ligand_heavy"]],
            frame_nm[groups["ligand_heavy"]],
        ),
        "protein_backbone_RMSD_A": 10.0
        * float(
            np.sqrt(
                np.mean(
                    np.sum(
                        (
                            frame_nm[groups["backbone"]]
                            - reference_nm[groups["backbone"]]
                        )
                        ** 2,
                        axis=1,
                    )
                )
            )
        ),
        "registered_target_O_to_site1_Ni_A": min(
            10.0 * float(np.linalg.norm(frame_nm[index] - frame_nm[ni_index]))
            for index in target_indices
        ),
    }
    for site_label, site in groups["f430"].items():
        for nitrogen in formal.NI_N_NAMES:
            result[f"{site_label}_Ni_{nitrogen}_A"] = 10.0 * float(
                np.linalg.norm(
                    frame_nm[site["by_name"]["NI"]]
                    - frame_nm[site["by_name"][nitrogen]]
                )
            )
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--production-root", type=Path, required=True)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--homology-map", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--require-all", action="store_true")
    args = parser.parse_args()

    manifest_hash = sha256(args.manifest)
    protocol_hash = sha256(args.protocol)
    homology_map_hash = sha256(args.homology_map)
    per_run_script_hash = sha256(Path(formal.__file__).resolve())
    runs = []
    missing = []
    for entry in read_manifest(args.manifest):
        run_id = entry["run_id"]
        run_dir = args.production_root / run_id
        analysis_dir = args.analysis_root / "per_run" / run_id
        dcd_path = analysis_dir / "whole_unwrapped_backbone_aligned_50ps_200ns_v01.dcd"
        marker_path = analysis_dir / "analysis_complete_200ns_v01.json"
        if not dcd_path.exists() or not marker_path.exists():
            missing.append(run_id)
            continue
        marker = json.loads(marker_path.read_text(encoding="utf-8"))
        if (
            marker.get("run_id") != run_id
            or marker.get("status") != "FORMAL_DCD_200NS_ANALYSIS_COMPLETE"
            or marker.get("source_DCD_chunk_hash_verification_pass") is not True
        ):
            raise RuntimeError(f"{run_id}: invalid formal analysis completion marker")
        expected_identity = {
            "analysis_script_sha256": per_run_script_hash,
            "protocol_sha256": protocol_hash,
            "manifest_sha256": manifest_hash,
            "homology_map_sha256": homology_map_hash,
        }
        if any(marker.get(field) != expected for field, expected in expected_identity.items()):
            raise RuntimeError(f"{run_id}: aligned DCD marker identity mismatch")
        provenance_path = analysis_dir / "source_DCD_provenance_200ns_v01.tsv"
        expected_provenance_hash = marker.get("artifact_sha256", {}).get(provenance_path.name)
        if expected_provenance_hash != sha256(provenance_path):
            raise RuntimeError(f"{run_id}: source provenance marker hash mismatch")
        provenance = read_tsv(provenance_path)
        if len(provenance) != EXPECTED_CHUNKS:
            raise RuntimeError(
                f"{run_id}: expected {EXPECTED_CHUNKS} source-DCD provenance rows"
            )
        for chunk_index, source in enumerate(provenance, start=1):
            expected_dcd_relative = f"chunks/chunk_{chunk_index:04d}/solute_50ps_v01.dcd"
            expected_marker_relative = f"chunks/chunk_{chunk_index:04d}/chunk_complete_v01.json"
            if not (
                source["run_id"] == run_id
                and int(source["chunk_index"]) == chunk_index
                and source["source_DCD_relative_path"] == expected_dcd_relative
                and source["chunk_marker_relative_path"] == expected_marker_relative
                and source["production_marker_DCD_hash_match"] == "True"
            ):
                raise RuntimeError(f"{run_id}: invalid source provenance row {chunk_index}")
            source_dcd = run_dir / expected_dcd_relative
            source_marker = run_dir / expected_marker_relative
            if (
                sha256(source_dcd) != source["source_DCD_sha256"]
                or source_dcd.stat().st_size != int(source["source_DCD_bytes"])
                or sha256(source_marker) != source["chunk_marker_sha256"]
            ):
                raise RuntimeError(f"{run_id}: independent source hash mismatch at chunk {chunk_index}")
            production_marker = json.loads(source_marker.read_text(encoding="utf-8"))
            if not (
                production_marker.get("run_id") == run_id
                and int(production_marker.get("chunk_index", -1)) == chunk_index
                and float(production_marker.get("completed_production_ns", -1.0)) == float(chunk_index)
                and production_marker.get("artifact_sha256", {}).get(source_dcd.name) == source["source_DCD_sha256"]
            ):
                raise RuntimeError(f"{run_id}: production marker mismatch at chunk {chunk_index}")
        expected_hash = marker.get("artifact_sha256", {}).get(dcd_path.name)
        observed_hash = sha256(dcd_path)
        if expected_hash != observed_hash:
            raise RuntimeError(f"{run_id}: aligned DCD marker hash mismatch")
        topology_path = run_dir / "build/formal_solute_topology_v01.pdb.gz"
        state_path = run_dir / "build/formal_analysis_reference_state_v01.xml.gz"
        reference, ref_nm = reference_positions(state_path, topology_path)
        groups = formal.atom_groups(reference.topology)
        with md.open(str(dcd_path)) as handle:
            frame_count = len(handle)
        if frame_count != EXPECTED_FRAMES:
            raise RuntimeError(f"{run_id}: aligned DCD has {frame_count} frames")
        scanned_frames = 0
        for block in md.iterload(str(dcd_path), top=reference.topology, chunk=100):
            if block.n_atoms != reference.n_atoms or not np.isfinite(block.xyz).all():
                raise RuntimeError(f"{run_id}: full aligned-DCD coordinate scan failed")
            scanned_frames += block.n_frames
        if scanned_frames != EXPECTED_FRAMES:
            raise RuntimeError(f"{run_id}: full aligned-DCD scan counted {scanned_frames} frames")
        frames = md.load_frame(str(dcd_path), 0, top=reference.topology).join(
            md.load_frame(str(dcd_path), frame_count - 1, top=reference.topology)
        )
        if frames.n_atoms != reference.n_atoms or not np.isfinite(frames.xyz).all():
            raise RuntimeError(f"{run_id}: aligned DCD atom/finite-coordinate QA failed")
        first_expected, last_expected, metric_count = metric_rows(
            analysis_dir / "frame_metrics_50ps_200ns_v01.tsv"
        )
        if metric_count != EXPECTED_FRAMES:
            raise RuntimeError(f"{run_id}: frame-metric count mismatch")
        comparisons = {}
        maximum_difference = 0.0
        for frame_label, frame_nm, expected in (
            ("first", frames.xyz[0], first_expected),
            ("last", frames.xyz[1], last_expected),
        ):
            observed = observed_metrics(frame_nm, ref_nm, groups, entry["pose_id"])
            comparisons[frame_label] = {}
            for field, value in observed.items():
                expected_value = float(expected[field])
                difference = abs(value - expected_value)
                maximum_difference = max(maximum_difference, difference)
                comparisons[frame_label][field] = {
                    "DCD_recomputed_A": value,
                    "frame_table_A": expected_value,
                    "absolute_difference_A": difference,
                }
        passed = maximum_difference <= ABSOLUTE_TOLERANCE_A
        if not passed:
            raise RuntimeError(
                f"{run_id}: DCD scale/metric comparison max difference "
                f"{maximum_difference:.6f} A exceeds {ABSOLUTE_TOLERANCE_A:.3f} A"
            )
        runs.append(
            {
                "run_id": run_id,
                "array_index": int(entry["array_index"]),
                "aligned_DCD_sha256": observed_hash,
                "aligned_DCD_bytes": dcd_path.stat().st_size,
                "frame_count": frame_count,
                "fully_scanned_frame_count": scanned_frames,
                "atom_count": frames.n_atoms,
                "all_frame_coordinates_finite": True,
                "independently_verified_source_DCD_chunks": len(provenance),
                "unit_and_metric_comparison_pass": passed,
                "maximum_sample_metric_difference_A": maximum_difference,
                "comparisons": comparisons,
            }
        )

    if args.require_all and missing:
        raise RuntimeError("missing aligned DCDs: " + ", ".join(missing))
    result = {
        "schema_version": "formal-aligned-DCD-output-audit-200ns-v01",
        "timestamp_utc": utc_now(),
        "registered_trajectories": 36,
        "verified_aligned_DCDs": len(runs),
        "missing_aligned_DCDs": missing,
        "total_verified_frames": len(runs) * EXPECTED_FRAMES,
        "verified_source_DCD_chunks": sum(run["independently_verified_source_DCD_chunks"] for run in runs),
        "absolute_metric_tolerance_A": ABSOLUTE_TOLERANCE_A,
        "all_verified_pass": all(
            run["all_frame_coordinates_finite"]
            and run["independently_verified_source_DCD_chunks"] == EXPECTED_CHUNKS
            and run["unit_and_metric_comparison_pass"]
            for run in runs
        ),
        "all_aligned_DCD_frames_scanned": True,
        "production_source_DCD_hash_verification_pass": all(
            run["independently_verified_source_DCD_chunks"] == EXPECTED_CHUNKS
            for run in runs
        ),
        "audit_script_sha256": sha256(Path(__file__).resolve()),
        "per_run_analysis_script_sha256": per_run_script_hash,
        "manifest_sha256": manifest_hash,
        "protocol_sha256": protocol_hash,
        "homology_map_sha256": homology_map_hash,
        "runs": runs,
    }
    atomic_json(args.output, result)
    print(
        json.dumps(
            {
                "verified": len(runs),
                "missing": missing,
                "frames": len(runs) * EXPECTED_FRAMES,
                "all_verified_pass": result["all_verified_pass"],
                "output": str(args.output),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
