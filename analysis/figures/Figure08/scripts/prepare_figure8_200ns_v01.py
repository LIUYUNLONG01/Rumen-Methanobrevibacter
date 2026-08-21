#!/usr/bin/env python3
"""Audit the corrected 36 x 200-ns release and freeze Figure 8 source data."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests


FIGURE_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
RAW = FIGURE_ROOT / "source_data/aggregate_200ns_v01"
PROVENANCE = FIGURE_ROOT / "provenance"
OUT = FIGURE_ROOT / "source_data/derived_200ns_v01"
QA = FIGURE_ROOT / "QA"

RECEPTORS = [f"REP{i:02d}" for i in range(1, 7)]
POSES = ["HYDROXYL", "NITRATE"]
DISPLAY = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}

METRICS = {
    "ligand_RMSD": {
        "primary": "primary_20_200ns_ligand_RMSD_median_A",
        "original": "original_20_100ns_ligand_RMSD_median_A",
        "extension": "extension_100_200ns_ligand_RMSD_median_A",
        "frame": "ligand_heavy_RMSD_site1_F430_aligned_A",
        "direction": "lower",
    },
    "target_O_Ni": {
        "primary": "primary_20_200ns_target_O_Ni_median_A",
        "original": "original_20_100ns_target_O_Ni_median_A",
        "extension": "extension_100_200ns_target_O_Ni_median_A",
        "frame": "registered_target_O_to_site1_Ni_A",
        "direction": "lower",
    },
    "pose_retained": {
        "primary": "primary_20_200ns_pose_retained_4A_5A_occupancy",
        "original": "original_20_100ns_pose_retained_occupancy",
        "extension": "extension_100_200ns_pose_retained_occupancy",
        "frame": "pose_retained_primary_4A_5A",
        "direction": "higher",
    },
    "pre_reactive": {
        "primary": "primary_20_200ns_pre_reactive_O_Ni_le_4A_occupancy",
        "original": "original_20_100ns_pre_reactive_occupancy",
        "extension": "extension_100_200ns_pre_reactive_occupancy",
        "frame": "pre_reactive_O_Ni_le_4A",
        "direction": "higher",
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def relative(path: Path) -> str:
    return str(path.resolve().relative_to(REPO_ROOT.resolve()))


def compare_numeric(observed: float, expected: float, tolerance: float = 1e-9) -> float:
    difference = abs(float(observed) - float(expected))
    if not math.isfinite(difference) or difference > tolerance:
        raise AssertionError(
            f"numeric mismatch: observed={observed}, expected={expected}, diff={difference}"
        )
    return difference


def load_inputs() -> dict[str, pd.DataFrame]:
    names = {
        "frames": "formal_MD_frame_metrics_50ps_200ns_v01.tsv",
        "trajectories": "formal_MD_trajectory_summary_200ns_v01.tsv",
        "cells": "formal_MD_cell_summary_200ns_v01.tsv",
        "survival": "formal_MD_pose_survival_200ns_v01.tsv",
        "homolog_runs": "formal_MD_homolog_contact_occupancy_200ns_v01.tsv",
        "homolog_cells": "formal_MD_homolog_contact_cell_summary_200ns_v01.tsv",
        "f430": "formal_MD_F430_QA_200ns_v01.tsv",
    }
    return {key: pd.read_csv(RAW / filename, sep="\t") for key, filename in names.items()}


def verify_registered_hashes() -> tuple[int, list[str]]:
    audit_path = RAW / "formal_MD_200ns_analysis_audit_v01.json"
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    failures: list[str] = []
    registered = audit["aggregate_artifact_sha256"]
    for filename, expected in registered.items():
        path = RAW / filename
        if not path.is_file() or sha256(path) != expected:
            failures.append(filename)
    return len(registered), failures


def independent_audit(tables: dict[str, pd.DataFrame]) -> dict[str, object]:
    frames = tables["frames"]
    trajectories = tables["trajectories"]
    cells = tables["cells"]
    homolog_runs = tables["homolog_runs"]
    homolog_cells = tables["homolog_cells"]

    registered_hashes, hash_failures = verify_registered_hashes()
    if hash_failures:
        raise AssertionError(f"aggregate hash failures: {hash_failures}")

    completion = json.loads(
        (PROVENANCE / "formal_MD_200ns_completion_audit_v01.json").read_text(encoding="utf-8")
    )
    aligned = json.loads(
        (PROVENANCE / "formal_aligned_DCD_output_audit_200ns_v01.json").read_text(
            encoding="utf-8"
        )
    )
    aggregate = json.loads(
        (RAW / "formal_MD_200ns_analysis_audit_v01.json").read_text(encoding="utf-8")
    )
    decision = json.loads(
        (RAW / "formal_MD_200ns_convergence_decision_v01.json").read_text(encoding="utf-8")
    )

    if completion.get("decision") != "PASS_36_OF_36":
        raise AssertionError("production completion audit did not pass 36/36")
    if completion.get("verified_complete_chunks") != 7200:
        raise AssertionError("production completion audit did not verify 7,200 chunks")
    if not aligned.get("all_verified_pass"):
        raise AssertionError("independent aligned-DCD audit failed")
    if aligned.get("verified_aligned_DCDs") != 36:
        raise AssertionError("independent audit did not verify 36 aligned DCDs")
    if not aligned.get("production_source_DCD_hash_verification_pass"):
        raise AssertionError("source-DCD hash verification failed")

    if len(frames) != 144000 or frames["run_id"].nunique() != 36:
        raise AssertionError("expected 144,000 frames from 36 trajectories")
    if frames.duplicated(["run_id", "frame_index"]).any():
        raise AssertionError("duplicate run/frame identity")
    if len(trajectories) != 36 or trajectories["run_id"].nunique() != 36:
        raise AssertionError("trajectory summary is not 36 unique trajectories")
    if len(cells) != 12 or cells.duplicated(["receptor_id", "pose_id"]).any():
        raise AssertionError("cell summary is not 12 unique receptor-pose cells")
    if len(homolog_runs) != 288 or homolog_runs.duplicated(
        ["run_id", "homology_label"]
    ).any():
        raise AssertionError("homolog contact table is not 36 x 8 unique rows")
    if len(homolog_cells) != 96:
        raise AssertionError("homolog contact cell table is not 12 x 8 rows")

    expected_time = np.arange(1, 4001, dtype=float) * 0.05
    f430_columns = [
        f"site{site}_{label}_Ni_N{nitrogen}_A"
        for site, label in ((1, "H700"), (2, "I800"))
        for nitrogen in (1, 2, 3, 6)
    ]
    trajectory_differences: list[float] = []
    recalculated_f430_min = float("inf")
    recalculated_f430_max = float("-inf")

    for run_id, group in frames.groupby("run_id", sort=False):
        group = group.sort_values("frame_index")
        if len(group) != 4000:
            raise AssertionError(f"{run_id}: expected 4,000 frames")
        if not np.array_equal(group["frame_index"].to_numpy(), np.arange(1, 4001)):
            raise AssertionError(f"{run_id}: non-contiguous frame index")
        if not np.allclose(group["time_ns"].to_numpy(), expected_time, rtol=0.0, atol=1e-12):
            raise AssertionError(f"{run_id}: invalid 50-ps time axis")
        if not np.isfinite(group.select_dtypes(include=[np.number]).to_numpy()).all():
            raise AssertionError(f"{run_id}: non-finite numeric metric")

        expected_pose = (
            group["ligand_heavy_RMSD_site1_F430_aligned_A"].le(4.0)
            & group["registered_target_O_to_site1_Ni_A"].le(5.0)
        )
        expected_pre = group["registered_target_O_to_site1_Ni_A"].le(4.0)
        expected_f430 = group[f430_columns].ge(1.75).all(axis=1) & group[f430_columns].le(
            2.35
        ).all(axis=1)
        if not np.array_equal(expected_pose.to_numpy(), group["pose_retained_primary_4A_5A"]):
            raise AssertionError(f"{run_id}: pose-state mismatch")
        if not np.array_equal(expected_pre.to_numpy(), group["pre_reactive_O_Ni_le_4A"]):
            raise AssertionError(f"{run_id}: pre-reactive-state mismatch")
        if not np.array_equal(expected_f430.to_numpy(), group["dual_F430_Ni_N_joint_integrity"]):
            raise AssertionError(f"{run_id}: F430-state mismatch")

        primary = group[group["time_ns"].between(20.0, 200.0, inclusive="both")]
        if len(primary) != 3601:
            raise AssertionError(f"{run_id}: expected 3,601 primary-window frames")
        published = trajectories.loc[trajectories["run_id"].eq(run_id)].iloc[0]
        recalculated = {
            "primary_20_200ns_frame_count": len(primary),
            "primary_20_200ns_ligand_RMSD_median_A": primary[
                "ligand_heavy_RMSD_site1_F430_aligned_A"
            ].median(),
            "primary_20_200ns_target_O_Ni_median_A": primary[
                "registered_target_O_to_site1_Ni_A"
            ].median(),
            "primary_20_200ns_pose_retained_4A_5A_occupancy": expected_pose.loc[
                primary.index
            ].mean(),
            "primary_20_200ns_pre_reactive_O_Ni_le_4A_occupancy": expected_pre.loc[
                primary.index
            ].mean(),
            "dual_F430_joint_integrity_occupancy_all_frames": expected_f430.mean(),
        }
        for field, observed in recalculated.items():
            trajectory_differences.append(compare_numeric(observed, published[field]))
        recalculated_f430_min = min(
            recalculated_f430_min, float(group[f430_columns].min().min())
        )
        recalculated_f430_max = max(
            recalculated_f430_max, float(group[f430_columns].max().max())
        )

    cell_differences: list[float] = []
    for (receptor, pose), group in trajectories.groupby(["receptor_id", "pose_id"]):
        if len(group) != 3 or set(group["replicate"]) != {1, 2, 3}:
            raise AssertionError(f"{receptor}/{pose}: incomplete replicate set")
        published = cells.loc[
            cells["receptor_id"].eq(receptor) & cells["pose_id"].eq(pose)
        ].iloc[0]
        checks = {
            "primary_20_200ns_ligand_RMSD_replicate_mean_of_medians_A": group[
                METRICS["ligand_RMSD"]["primary"]
            ].mean(),
            "primary_20_200ns_ligand_RMSD_replicate_SD_of_medians_A": group[
                METRICS["ligand_RMSD"]["primary"]
            ].std(ddof=1),
            "primary_20_200ns_target_O_Ni_replicate_mean_of_medians_A": group[
                METRICS["target_O_Ni"]["primary"]
            ].mean(),
            "primary_20_200ns_target_O_Ni_replicate_SD_of_medians_A": group[
                METRICS["target_O_Ni"]["primary"]
            ].std(ddof=1),
            "primary_20_200ns_pose_retained_replicate_mean_occupancy": group[
                METRICS["pose_retained"]["primary"]
            ].mean(),
            "primary_20_200ns_pose_retained_replicate_SD_occupancy": group[
                METRICS["pose_retained"]["primary"]
            ].std(ddof=1),
            "primary_20_200ns_pre_reactive_replicate_mean_occupancy": group[
                METRICS["pre_reactive"]["primary"]
            ].mean(),
        }
        for field, observed in checks.items():
            cell_differences.append(compare_numeric(observed, published[field]))

    return {
        "schema_version": "figure8-200ns-independent-audit-v01",
        "status": "PASS",
        "release_status": aggregate["release_status"],
        "completion_decision": completion["decision"],
        "aligned_DCD_audit_pass": aligned["all_verified_pass"],
        "registered_aggregate_hashes_verified": registered_hashes,
        "aggregate_hash_failures": hash_failures,
        "verified_trajectories": int(trajectories["run_id"].nunique()),
        "verified_frames": len(frames),
        "verified_source_DCD_chunks": aligned["verified_source_DCD_chunks"],
        "verified_aligned_DCDs": aligned["verified_aligned_DCDs"],
        "maximum_recalculated_trajectory_difference": max(trajectory_differences),
        "maximum_recalculated_cell_difference": max(cell_differences),
        "F430_all_trajectories_pass": bool(trajectories["F430_trajectory_gate_pass"].all()),
        "F430_global_Ni_N_min_A": recalculated_f430_min,
        "F430_global_Ni_N_max_A": recalculated_f430_max,
        "trajectories_passing_within_convergence": int(
            trajectories["within_trajectory_convergence_pass"].sum()
        ),
        "cells_passing_between_replicate_gate": int(
            cells["between_replicate_convergence_pass"].sum()
        ),
        "cells_passing_all_convergence_gates": int(cells["cell_convergence_pass"].sum()),
        "convergence_decision": decision["convergence_decision"],
        "claim_boundary": decision["claim_boundary"],
        "source_paths": {
            "aggregate": relative(RAW),
            "completion_audit": relative(
                PROVENANCE / "formal_MD_200ns_completion_audit_v01.json"
            ),
            "aligned_DCD_audit": relative(
                PROVENANCE / "formal_aligned_DCD_output_audit_200ns_v01.json"
            ),
        },
    }


def receptor_permutation_test(
    values: np.ndarray, rng: np.random.Generator, permutations: int
) -> tuple[float, float, float]:
    grouped = values.reshape(6, 3)
    grand = values.mean()
    between = 3.0 * np.square(grouped.mean(axis=1) - grand).sum()
    total = np.square(values - grand).sum()
    within = total - between
    observed_f = (between / 5.0) / (within / 12.0) if within > 0 else np.inf
    random_order = np.argsort(rng.random((permutations, 18)), axis=1)
    shuffled = values[random_order].reshape(permutations, 6, 3)
    means = shuffled.mean(axis=2)
    perm_between = 3.0 * np.square(means - grand).sum(axis=1)
    perm_within = total - perm_between
    perm_f = (perm_between / 5.0) / (perm_within / 12.0)
    p_value = (np.count_nonzero(perm_f >= observed_f - 1e-12) + 1) / (permutations + 1)
    eta_squared = between / total if total > 0 else np.nan
    return float(observed_f), float(p_value), float(eta_squared)


def factorial_design_matrices(trajectories: pd.DataFrame) -> dict[str, np.ndarray]:
    receptor = trajectories["receptor_id"].to_numpy()
    pose = trajectories["pose_id"].to_numpy()
    intercept = np.ones((len(trajectories), 1), dtype=float)
    receptor_terms = np.column_stack([receptor == value for value in RECEPTORS[1:]]).astype(
        float
    )
    pose_term = (pose == "NITRATE").astype(float)[:, None]
    interaction_terms = receptor_terms * pose_term
    return {
        "pose_only": np.column_stack([intercept, pose_term]),
        "receptor_only": np.column_stack([intercept, receptor_terms]),
        "additive": np.column_stack([intercept, receptor_terms, pose_term]),
        "full": np.column_stack([intercept, receptor_terms, pose_term, interaction_terms]),
    }


def freedman_lane_test(
    values: np.ndarray,
    reduced: np.ndarray,
    full: np.ndarray,
    exchangeability_groups: list[np.ndarray],
    rng: np.random.Generator,
    permutations: int,
    batch_size: int = 5000,
) -> tuple[float, float, float]:
    reduced_pinv = np.linalg.pinv(reduced)
    full_pinv = np.linalg.pinv(full)
    fitted_reduced = reduced @ (reduced_pinv @ values)
    reduced_residual = values - fitted_reduced
    reduced_sse = float(np.square(reduced_residual).sum())
    full_residual = values - full @ (full_pinv @ values)
    full_sse = float(np.square(full_residual).sum())
    numerator_df = full.shape[1] - reduced.shape[1]
    denominator_df = len(values) - full.shape[1]
    observed_f = ((reduced_sse - full_sse) / numerator_df) / (full_sse / denominator_df)
    exceedances = 0
    completed = 0
    base_indices = np.arange(len(values))
    while completed < permutations:
        count = min(batch_size, permutations - completed)
        permutation_indices = np.broadcast_to(base_indices, (count, len(values))).copy()
        for indices in exchangeability_groups:
            random_order = np.argsort(rng.random((count, len(indices))), axis=1)
            permutation_indices[:, indices] = indices[random_order]
        permuted_values = fitted_reduced[:, None] + reduced_residual[permutation_indices].T
        reduced_error = permuted_values - reduced @ (reduced_pinv @ permuted_values)
        full_error = permuted_values - full @ (full_pinv @ permuted_values)
        permuted_reduced_sse = np.square(reduced_error).sum(axis=0)
        permuted_full_sse = np.square(full_error).sum(axis=0)
        permuted_f = (
            (permuted_reduced_sse - permuted_full_sse) / numerator_df
        ) / (permuted_full_sse / denominator_df)
        exceedances += int(np.count_nonzero(permuted_f >= observed_f - 1e-12))
        completed += count
    p_value = (exceedances + 1) / (permutations + 1)
    partial_eta_squared = (reduced_sse - full_sse) / reduced_sse if reduced_sse > 0 else np.nan
    return float(observed_f), float(p_value), float(partial_eta_squared)


def statistical_tests(trajectories: pd.DataFrame, permutations: int = 99999) -> pd.DataFrame:
    rng = np.random.default_rng(20260821)
    rows: list[dict[str, object]] = []
    factorial = trajectories.sort_values(["receptor_id", "pose_id", "replicate"]).reset_index(
        drop=True
    )
    matrices = factorial_design_matrices(factorial)
    pose_groups = [
        np.flatnonzero(factorial["pose_id"].to_numpy() == pose) for pose in POSES
    ]
    receptor_groups = [
        np.flatnonzero(factorial["receptor_id"].to_numpy() == receptor)
        for receptor in RECEPTORS
    ]
    all_rows = [np.arange(len(factorial))]
    for metric, metadata in METRICS.items():
        column = metadata["primary"]
        for pose in POSES:
            subset = trajectories[trajectories["pose_id"].eq(pose)].sort_values(
                ["receptor_id", "replicate"]
            )
            statistic, p_value, eta_squared = receptor_permutation_test(
                subset[column].to_numpy(dtype=float), rng, permutations
            )
            rows.append(
                {
                    "test_family": "receptor_effect_within_pose",
                    "metric": metric,
                    "pose": pose,
                    "statistic": statistic,
                    "effect_name": "eta_squared",
                    "effect": eta_squared,
                    "permutation_p": p_value,
                    "permutations": permutations,
                    "statistical_unit": "independent trajectory; conditional on each representative receptor",
                }
            )

        factorial_values = factorial[column].to_numpy(dtype=float)
        for family, reduced_name, groups, interpretation in (
            (
                "receptor_associated_omnibus_controlling_pose",
                "pose_only",
                pose_groups,
                "pose-preserving Freedman-Lane residual permutation",
            ),
            (
                "pose_associated_omnibus_controlling_receptor",
                "receptor_only",
                receptor_groups,
                "receptor-preserving Freedman-Lane residual permutation",
            ),
            (
                "receptor_by_pose_interaction",
                "additive",
                all_rows,
                "Freedman-Lane residual permutation of the additive model",
            ),
        ):
            statistic, p_value, partial_eta_squared = freedman_lane_test(
                factorial_values,
                matrices[reduced_name],
                matrices["full"],
                groups,
                rng,
                permutations,
            )
            rows.append(
                {
                    "test_family": family,
                    "metric": metric,
                    "pose": "BOTH",
                    "statistic": statistic,
                    "effect_name": "partial_eta_squared",
                    "effect": partial_eta_squared,
                    "permutation_p": p_value,
                    "permutations": permutations,
                    "statistical_unit": (
                        "independent trajectory; conditional on each representative receptor; "
                        + interpretation
                    ),
                }
            )
    output = pd.DataFrame(rows)
    for family in output["test_family"].unique():
        mask = output["test_family"].eq(family)
        output.loc[mask, "BH_FDR_q_within_family"] = multipletests(
            output.loc[mask, "permutation_p"], method="fdr_bh"
        )[1]
    return output


def time_series(frames: pd.DataFrame) -> pd.DataFrame:
    data = frames.copy()
    data["time_bin_ns"] = np.ceil(data["time_ns"]).astype(int)
    outputs: list[pd.DataFrame] = []
    for metric in ("ligand_RMSD", "target_O_Ni"):
        column = METRICS[metric]["frame"]
        per_run = (
            data.groupby(
                ["run_id", "receptor_id", "pose_id", "replicate", "time_bin_ns"],
                as_index=False,
            )[column]
            .median()
            .rename(columns={column: "trajectory_median"})
        )
        cell = (
            per_run.groupby(["receptor_id", "pose_id", "time_bin_ns"])[
                "trajectory_median"
            ]
            .agg(mean="mean", minimum="min", maximum="max", SD="std", trajectories="size")
            .reset_index()
        )
        cell.insert(3, "metric", metric)
        outputs.append(cell)
    output = pd.concat(outputs, ignore_index=True)
    if len(output) != 4800 or not output["trajectories"].eq(3).all():
        raise AssertionError("incomplete 200-ns time-series table")
    return output


def cell_effect_table(trajectories: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for receptor in RECEPTORS:
        for pose in POSES:
            group = trajectories[
                trajectories["receptor_id"].eq(receptor) & trajectories["pose_id"].eq(pose)
            ]
            row: dict[str, object] = {
                "receptor_id": receptor,
                "display_label": DISPLAY[receptor],
                "pose_id": pose,
                "independent_trajectories": len(group),
                "within_convergence_pass_count": int(
                    group["within_trajectory_convergence_pass"].sum()
                ),
                "F430_pass_count": int(group["F430_trajectory_gate_pass"].sum()),
                "initialized_pose_loss_events": int(
                    group["initialized_pose_loss_event_observed_all_production"].sum()
                ),
            }
            for metric, metadata in METRICS.items():
                values = group[metadata["primary"]].to_numpy(dtype=float)
                row[f"{metric}_mean"] = values.mean()
                row[f"{metric}_SD"] = values.std(ddof=1)
                row[f"{metric}_minimum"] = values.min()
                row[f"{metric}_maximum"] = values.max()
            rows.append(row)
    return pd.DataFrame(rows)


def window_stability(trajectories: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, object]] = []
    summaries: list[dict[str, object]] = []
    for metric, metadata in METRICS.items():
        metric_rows: list[dict[str, object]] = []
        for receptor in RECEPTORS:
            for pose in POSES:
                group = trajectories[
                    trajectories["receptor_id"].eq(receptor)
                    & trajectories["pose_id"].eq(pose)
                ]
                original = group[metadata["original"]].to_numpy(dtype=float)
                extension = group[metadata["extension"]].to_numpy(dtype=float)
                row = {
                    "metric": metric,
                    "direction": metadata["direction"],
                    "receptor_id": receptor,
                    "display_label": DISPLAY[receptor],
                    "pose_id": pose,
                    "original_20_100ns_mean": original.mean(),
                    "original_20_100ns_SD": original.std(ddof=1),
                    "extension_100_200ns_mean": extension.mean(),
                    "extension_100_200ns_SD": extension.std(ddof=1),
                    "extension_minus_original": extension.mean() - original.mean(),
                }
                metric_rows.append(row)
                rows.append(row)
        metric_frame = pd.DataFrame(metric_rows)
        ascending = metadata["direction"] == "lower"
        metric_frame["original_rank"] = metric_frame["original_20_100ns_mean"].rank(
            method="average", ascending=ascending
        )
        metric_frame["extension_rank"] = metric_frame["extension_100_200ns_mean"].rank(
            method="average", ascending=ascending
        )
        metric_frame["absolute_rank_shift"] = (
            metric_frame["extension_rank"] - metric_frame["original_rank"]
        ).abs()
        for record in metric_frame.to_dict("records"):
            for index, existing in enumerate(rows):
                if (
                    existing["metric"] == record["metric"]
                    and existing["receptor_id"] == record["receptor_id"]
                    and existing["pose_id"] == record["pose_id"]
                ):
                    rows[index] = record
                    break
        result = spearmanr(
            metric_frame["original_20_100ns_mean"],
            metric_frame["extension_100_200ns_mean"],
        )
        summaries.append(
            {
                "metric": metric,
                "cells": len(metric_frame),
                "spearman_rho": float(result.statistic),
                "spearman_p": float(result.pvalue),
                "median_absolute_rank_shift": float(
                    metric_frame["absolute_rank_shift"].median()
                ),
                "maximum_absolute_rank_shift": float(
                    metric_frame["absolute_rank_shift"].max()
                ),
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(summaries)


def convergence_matrix(
    trajectories: pd.DataFrame, cells: pd.DataFrame
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for receptor in RECEPTORS:
        for pose in POSES:
            group = trajectories[
                trajectories["receptor_id"].eq(receptor) & trajectories["pose_id"].eq(pose)
            ]
            cell = cells[
                cells["receptor_id"].eq(receptor) & cells["pose_id"].eq(pose)
            ].iloc[0]
            rows.append(
                {
                    "receptor_id": receptor,
                    "display_label": DISPLAY[receptor],
                    "pose_id": pose,
                    "within_trajectory_pass_count": int(
                        group["within_trajectory_convergence_pass"].sum()
                    ),
                    "between_replicate_pass": bool(
                        cell["between_replicate_convergence_pass"]
                    ),
                    "all_convergence_gates_pass": bool(cell["cell_convergence_pass"]),
                    "final_half_ligand_RMSD_replicate_median_range_A": cell[
                        "final_half_ligand_RMSD_replicate_median_range_A"
                    ],
                    "final_half_target_O_Ni_replicate_median_range_A": cell[
                        "final_half_target_O_Ni_replicate_median_range_A"
                    ],
                    "final_half_pose_occupancy_replicate_range": cell[
                        "final_half_pose_occupancy_replicate_range"
                    ],
                }
            )
    return pd.DataFrame(rows)


def threshold_sensitivity(trajectories: pd.DataFrame) -> pd.DataFrame:
    thresholds = {
        "3A_5A": "primary_20_200ns_pose_retained_3A_5A_occupancy",
        "4A_5A_primary": "primary_20_200ns_pose_retained_4A_5A_occupancy",
        "4A_6A": "primary_20_200ns_pose_retained_4A_6A_occupancy",
        "5A_8A": "primary_20_200ns_pose_retained_5A_8A_occupancy",
    }
    rows: list[dict[str, object]] = []
    for (receptor, pose), group in trajectories.groupby(["receptor_id", "pose_id"]):
        for label, column in thresholds.items():
            values = group[column].to_numpy(dtype=float)
            rows.append(
                {
                    "receptor_id": receptor,
                    "display_label": DISPLAY[receptor],
                    "pose_id": pose,
                    "threshold": label,
                    "replicate_mean_occupancy": values.mean(),
                    "replicate_SD_occupancy": values.std(ddof=1),
                    "replicate_minimum_occupancy": values.min(),
                    "replicate_maximum_occupancy": values.max(),
                }
            )
    return pd.DataFrame(rows)


def write_table(path: Path, frame: pd.DataFrame) -> None:
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    QA.mkdir(parents=True, exist_ok=True)
    tables = load_inputs()
    audit = independent_audit(tables)

    derived = {
        "Figure8_time_series_source_data_200ns_v01.tsv": time_series(tables["frames"]),
        "Figure8_trajectory_level_source_data_200ns_v01.tsv": tables["trajectories"],
        "Figure8_cell_level_source_data_200ns_v01.tsv": tables["cells"],
        "Figure8_pose_survival_source_data_200ns_v01.tsv": tables["survival"],
        "Figure8_homolog_contact_source_data_200ns_v01.tsv": tables["homolog_cells"],
        "Figure8_receptor_pose_effects_200ns_v01.tsv": cell_effect_table(
            tables["trajectories"]
        ),
        "Figure8_statistical_tests_200ns_v01.tsv": statistical_tests(tables["trajectories"]),
        "Figure8_convergence_matrix_200ns_v01.tsv": convergence_matrix(
            tables["trajectories"], tables["cells"]
        ),
        "Figure8_threshold_sensitivity_200ns_v01.tsv": threshold_sensitivity(
            tables["trajectories"]
        ),
    }
    stability, stability_summary = window_stability(tables["trajectories"])
    derived["Figure8_window_stability_200ns_v01.tsv"] = stability
    derived["Figure8_window_stability_summary_200ns_v01.tsv"] = stability_summary

    for filename, frame in derived.items():
        write_table(OUT / filename, frame)

    audit_path = QA / "Figure8_200ns_independent_audit_v01.json"
    audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    provenance = {
        "schema_version": "figure8-200ns-source-data-provenance-v01",
        "status": "PASS",
        "source_aggregate": relative(RAW),
        "source_aggregate_audit_sha256": sha256(
            RAW / "formal_MD_200ns_analysis_audit_v01.json"
        ),
        "analysis_windows_ns": {
            "primary": [20, 200],
            "original": [20, 100],
            "extension_validation": [100, 200],
            "within_trajectory_blocks": [[160, 180], [180, 200]],
        },
        "frame_resolution_ns": 0.05,
        "plot_bin_ns": 1,
        "time_series_definition": (
            "mean and min-max envelope of three independent 1-ns trajectory medians"
        ),
        "statistical_unit": (
            "independent trajectory, conditional on one representative structure per receptor state"
        ),
        "permutation_seed": 20260821,
        "permutations": 99999,
        "claim_boundary": audit["claim_boundary"],
        "derived_artifacts": {
            filename: {"rows": len(frame), "sha256": sha256(OUT / filename)}
            for filename, frame in derived.items()
        },
        "independent_audit": relative(audit_path),
        "independent_audit_sha256": sha256(audit_path),
    }
    provenance_path = OUT / "Figure8_source_data_provenance_200ns_v01.json"
    provenance_path.write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    manifest_rows = []
    for path in sorted([*OUT.glob("*"), audit_path]):
        if path.is_file() and path.name != "Figure8_artifact_manifest_200ns_v01.tsv":
            manifest_rows.append(
                {
                    "artifact": relative(path),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
    write_table(OUT / "Figure8_artifact_manifest_200ns_v01.tsv", pd.DataFrame(manifest_rows))

    print(
        json.dumps(
            {
                "status": "PASS",
                "release_status": audit["release_status"],
                "frames": audit["verified_frames"],
                "trajectories": audit["verified_trajectories"],
                "within_convergence": audit["trajectories_passing_within_convergence"],
                "cells_all_gates": audit["cells_passing_all_convergence_gates"],
                "output": relative(OUT),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
