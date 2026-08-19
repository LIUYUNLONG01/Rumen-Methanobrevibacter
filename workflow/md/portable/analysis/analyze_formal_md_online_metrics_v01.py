#!/usr/bin/env python3
"""Analyze preregistered ligand-retention and convergence metrics from formal MD."""

import argparse
import csv
import json
import math
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path


WINDOWS_NS = ((20.0, 100.0), (10.0, 100.0), (30.0, 100.0), (50.0, 100.0))
BLOCKS_NS = ((60.0, 80.0), (80.0, 100.0))
POSE_RMSD_MAX_A = 4.0
TARGET_O_NI_PRIMARY_MAX_A = 5.0
TARGET_O_NI_SENSITIVITY_MAX_A = 6.0
PRE_REACTIVE_O_NI_MAX_A = 4.0
LOSS_DURATION_NS = 1.0


def finite_float(raw):
    try:
        value = float(raw)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def percentile(values, fraction):
    if not values:
        return None
    ordered = sorted(values)
    position = (len(ordered) - 1) * fraction
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    weight = position - lower
    return ordered[lower] * (1.0 - weight) + ordered[upper] * weight


def summarize(values):
    if not values:
        return {"n": 0, "median": None, "p05": None, "p95": None, "mean": None}
    return {
        "n": len(values),
        "median": statistics.median(values),
        "p05": percentile(values, 0.05),
        "p95": percentile(values, 0.95),
        "mean": statistics.fmean(values),
    }


def load_manifest(path):
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {row["run_id"]: row for row in rows}


def load_frames(run_dir):
    frames = []
    for path in sorted((run_dir / "chunks").glob("chunk_*/online_metrics_10ps_v01.tsv")):
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                time_ps = finite_float(row.get("production_time_ps"))
                rmsd = finite_float(row.get("ligand_heavy_RMSD_site1_F430_aligned_A"))
                target = finite_float(row.get("registered_target_O_to_site1_Ni_A"))
                protein_rmsd = finite_float(row.get("protein_backbone_RMSD_A"))
                if None in (time_ps, rmsd, target, protein_rmsd):
                    raise RuntimeError(f"non-finite required metric in {path}")
                retained_primary = (
                    rmsd <= POSE_RMSD_MAX_A and target <= TARGET_O_NI_PRIMARY_MAX_A
                )
                retained_sensitivity = (
                    rmsd <= POSE_RMSD_MAX_A
                    and target <= TARGET_O_NI_SENSITIVITY_MAX_A
                )
                frames.append(
                    {
                        "time_ns": time_ps / 1000.0,
                        "ligand_RMSD_A": rmsd,
                        "target_O_Ni_A": target,
                        "protein_backbone_RMSD_A": protein_rmsd,
                        "pose_retained": retained_primary,
                        "pose_retained_6A_sensitivity": retained_sensitivity,
                        "pre_reactive_like": target <= PRE_REACTIVE_O_NI_MAX_A,
                    }
                )
    return frames


def first_pose_loss_ns(frames):
    if len(frames) < 2:
        return None
    streak_start = None
    for frame in frames:
        if frame["pose_retained"]:
            streak_start = None
            continue
        if streak_start is None:
            streak_start = frame["time_ns"]
        if frame["time_ns"] - streak_start >= LOSS_DURATION_NS - 1e-9:
            return streak_start
    return None


def subset(frames, start_ns, end_ns):
    return [frame for frame in frames if start_ns < frame["time_ns"] <= end_ns]


def summarize_window(frames, start_ns, end_ns):
    selected = subset(frames, start_ns, end_ns)
    if not selected:
        return None
    rmsd = [frame["ligand_RMSD_A"] for frame in selected]
    target = [frame["target_O_Ni_A"] for frame in selected]
    protein = [frame["protein_backbone_RMSD_A"] for frame in selected]
    return {
        "start_ns": start_ns,
        "end_ns": end_ns,
        "frame_count": len(selected),
        "ligand_RMSD_A": summarize(rmsd),
        "target_O_Ni_A": summarize(target),
        "protein_backbone_RMSD_A": summarize(protein),
        "pose_retained_occupancy": statistics.fmean(
            frame["pose_retained"] for frame in selected
        ),
        "pose_retained_6A_sensitivity_occupancy": statistics.fmean(
            frame["pose_retained_6A_sensitivity"] for frame in selected
        ),
        "pre_reactive_like_occupancy": statistics.fmean(
            frame["pre_reactive_like"] for frame in selected
        ),
    }


def analyze_run(root, manifest_row):
    run_id = manifest_row["run_id"]
    run_dir = root / "results" / run_id
    status_path = run_dir / "run_status_v01.json"
    if not status_path.exists():
        return {
            "array_index": int(manifest_row["array_index"]),
            "run_id": run_id,
            "receptor_id": manifest_row["receptor_id"],
            "display_label": manifest_row["display_label"],
            "pose_id": manifest_row["pose_id"],
            "replicate": int(manifest_row["replicate"]),
            "status": "MISSING_TRAJECTORY",
        }
    status = json.loads(status_path.read_text())
    if status.get("status") != "TARGET_COMPLETE":
        return {
            "array_index": int(manifest_row["array_index"]),
            "run_id": run_id,
            "receptor_id": manifest_row["receptor_id"],
            "display_label": manifest_row["display_label"],
            "pose_id": manifest_row["pose_id"],
            "replicate": int(manifest_row["replicate"]),
            "status": status.get("status", "INCOMPLETE"),
        }
    frames = load_frames(run_dir)
    windows = {
        f"{int(start)}_{int(end)}ns": summarize_window(frames, start, end)
        for start, end in WINDOWS_NS
    }
    blocks = {
        f"{int(start)}_{int(end)}ns": summarize_window(frames, start, end)
        for start, end in BLOCKS_NS
    }
    block_60_80 = blocks["60_80ns"]
    block_80_100 = blocks["80_100ns"]
    deltas = {
        "target_O_Ni_median_abs_A": abs(
            block_80_100["target_O_Ni_A"]["median"]
            - block_60_80["target_O_Ni_A"]["median"]
        ),
        "ligand_RMSD_median_abs_A": abs(
            block_80_100["ligand_RMSD_A"]["median"]
            - block_60_80["ligand_RMSD_A"]["median"]
        ),
        "pose_retained_occupancy_abs": abs(
            block_80_100["pose_retained_occupancy"]
            - block_60_80["pose_retained_occupancy"]
        ),
    }
    within_pass = (
        deltas["target_O_Ni_median_abs_A"] <= 0.75
        and deltas["ligand_RMSD_median_abs_A"] <= 0.75
        and deltas["pose_retained_occupancy_abs"] <= 0.20
    )
    loss_time = first_pose_loss_ns(frames)
    return {
        "array_index": int(manifest_row["array_index"]),
        "run_id": run_id,
        "receptor_id": manifest_row["receptor_id"],
        "display_label": manifest_row["display_label"],
        "pose_id": manifest_row["pose_id"],
        "registered_pose_family": manifest_row["registered_pose_family"],
        "replicate": int(manifest_row["replicate"]),
        "status": "ANALYZED_100NS",
        "frame_count": len(frames),
        "windows": windows,
        "convergence_blocks": blocks,
        "within_trajectory_deltas": deltas,
        "within_trajectory_convergence_pass": within_pass,
        "initialized_pose_loss_event": loss_time is not None,
        "initialized_pose_loss_first_time_ns": loss_time,
        "initialized_pose_loss_interpretation": (
            "loss of the initialized pose, not a physical off-rate"
        ),
    }


def cell_summaries(runs):
    grouped = defaultdict(list)
    for run in runs:
        if run["status"] == "ANALYZED_100NS":
            grouped[(run["receptor_id"], run["pose_id"])].append(run)
    cells = []
    for (receptor_id, pose_id), members in sorted(grouped.items()):
        final_half = [member["windows"]["50_100ns"] for member in members]
        target_medians = [item["target_O_Ni_A"]["median"] for item in final_half]
        rmsd_medians = [item["ligand_RMSD_A"]["median"] for item in final_half]
        occupancies = [item["pose_retained_occupancy"] for item in final_half]
        between = {
            "target_O_Ni_median_range_A": max(target_medians) - min(target_medians),
            "ligand_RMSD_median_range_A": max(rmsd_medians) - min(rmsd_medians),
            "pose_retained_occupancy_range": max(occupancies) - min(occupancies),
        }
        between_pass = (
            len(members) == 3
            and between["target_O_Ni_median_range_A"] <= 2.0
            and between["ligand_RMSD_median_range_A"] <= 2.0
            and between["pose_retained_occupancy_range"] <= 0.35
        )
        cells.append(
            {
                "receptor_id": receptor_id,
                "display_label": members[0]["display_label"],
                "pose_id": pose_id,
                "registered_pose_family": members[0]["registered_pose_family"],
                "completed_replicates": len(members),
                "run_ids": [member["run_id"] for member in members],
                "primary_window_20_100ns": {
                    "ligand_RMSD_replicate_medians_A": [
                        member["windows"]["20_100ns"]["ligand_RMSD_A"]["median"]
                        for member in members
                    ],
                    "target_O_Ni_replicate_medians_A": [
                        member["windows"]["20_100ns"]["target_O_Ni_A"]["median"]
                        for member in members
                    ],
                    "pose_retained_replicate_occupancies": [
                        member["windows"]["20_100ns"]["pose_retained_occupancy"]
                        for member in members
                    ],
                    "pose_retained_6A_sensitivity_replicate_occupancies": [
                        member["windows"]["20_100ns"][
                            "pose_retained_6A_sensitivity_occupancy"
                        ]
                        for member in members
                    ],
                    "pre_reactive_replicate_occupancies": [
                        member["windows"]["20_100ns"]["pre_reactive_like_occupancy"]
                        for member in members
                    ],
                    "initialized_pose_loss_events": sum(
                        member["initialized_pose_loss_event"] for member in members
                    ),
                },
                "between_replicate_metrics": between,
                "between_replicate_convergence_pass": between_pass,
                "all_within_trajectory_convergence_pass": all(
                    member["within_trajectory_convergence_pass"] for member in members
                ),
                "cell_convergence_pass": between_pass
                and all(member["within_trajectory_convergence_pass"] for member in members),
            }
        )
    return cells


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    manifest = load_manifest(args.manifest)
    runs = [analyze_run(args.root, row) for row in manifest.values()]
    cells = cell_summaries(runs)
    completed = [run for run in runs if run["status"] == "ANALYZED_100NS"]
    missing = [run for run in runs if run["status"] != "ANALYZED_100NS"]
    result = {
        "schema_version": "formal_md_online_metric_analysis_v01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "registered_definitions": {
            "primary_window_ns": [20, 100],
            "sensitivity_windows_ns": [[10, 100], [30, 100]],
            "pose_retained": (
                "ligand heavy-atom RMSD <=4.0 A and registered target O-Ni <=5.0 A; "
                "dual-pose formal production plan dated 2026-08-05"
            ),
            "pose_retained_threshold_sensitivity": (
                "target O-Ni <=6.0 A with the same RMSD threshold; earlier general state "
                "registry dated 2026-08-04"
            ),
            "initialized_pose_loss": "pose_retained false continuously for >=1.0 ns",
            "pre_reactive_like_geometry": "registered target O-Ni <=4.0 A",
            "within_trajectory_convergence": (
                "absolute 60-80 vs 80-100 ns median differences <=0.75 A for target "
                "O-Ni and ligand RMSD, and occupancy difference <=0.20"
            ),
            "between_replicate_convergence": (
                "three-replicate 50-100 ns median ranges <=2.0 A and pose-retained "
                "occupancy range <=0.35"
            ),
        },
        "registered_run_count": len(runs),
        "completed_analyzed_run_count": len(completed),
        "missing_or_incomplete_runs": missing,
        "runs": runs,
        "cells": cells,
        "cell_count_with_three_replicates": sum(
            cell["completed_replicates"] == 3 for cell in cells
        ),
        "cell_count_converged": sum(cell["cell_convergence_pass"] for cell in cells),
        "all_registered_cells_complete": len(cells) == 12
        and all(cell["completed_replicates"] == 3 for cell in cells),
        "all_registered_cells_converged": len(cells) == 12
        and all(cell["cell_convergence_pass"] for cell in cells),
        "registered_extension_decision": (
            "BLOCKED_PENDING_MISSING_TRAJECTORY"
            if missing
            else "EXTEND_ALL_TO_200NS"
            if not all(cell["cell_convergence_pass"] for cell in cells)
            else "100NS_CONVERGENCE_CRITERIA_PASS"
        ),
        "claim_boundary": (
            "These metrics quantify bound-start geometric accommodation and initialized-pose "
            "retention. They are not binding free energies, physical dissociation rates, redox "
            "chemistry, N-O cleavage, or in vivo efficacy."
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
