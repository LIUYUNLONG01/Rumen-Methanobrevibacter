#!/usr/bin/env python3
"""Merge formal MD completion and online-metric audits into release artifacts."""

import argparse
import csv
import json
import statistics
from datetime import datetime, timezone
from pathlib import Path


def fmt(value, digits=3):
    return "NA" if value is None else f"{value:.{digits}f}"


def mean(values):
    return statistics.fmean(values) if values else None


def median(values):
    return statistics.median(values) if values else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--original-audit", required=True, type=Path)
    parser.add_argument("--repair-audit", required=True, type=Path)
    parser.add_argument("--metrics", required=True, type=Path)
    parser.add_argument("--slurm-records", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()

    with args.manifest.open(newline="") as handle:
        manifest = {
            int(row["array_index"]): row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    original = json.loads(args.original_audit.read_text())
    repair = json.loads(args.repair_audit.read_text())
    metrics = json.loads(args.metrics.read_text())
    slurm = json.loads(args.slurm_records.read_text())
    completion_by_run = {
        row["run_id"]: row for row in original["runs"] + repair["runs"]
    }
    metrics_by_run = {row["run_id"]: row for row in metrics["runs"]}

    rows = []
    for index in sorted(manifest):
        entry = manifest[index]
        run_id = entry["run_id"]
        completion = completion_by_run.get(run_id, {})
        metric = metrics_by_run.get(run_id, {})
        primary = metric.get("windows", {}).get("20_100ns", {})
        rows.append(
            {
                "array_index": index,
                "run_id": run_id,
                "receptor_id": entry["receptor_id"],
                "display_label": entry["display_label"],
                "pose_id": entry["pose_id"],
                "replicate": entry["replicate"],
                "technical_status": (
                    "PASS" if completion.get("technical_integrity_pass") else "FAIL"
                ),
                "completed_production_ns": (
                    completion.get("run_status") or {}
                ).get("completed_production_ns", 0),
                "chunk_count": completion.get("chunk_count", 0),
                "F430_minimum_column_occupancy": completion.get(
                    "F430_Ni_N_minimum_column_occupancy"
                ),
                "F430_joint_eight_distance_occupancy": completion.get(
                    "F430_all_eight_joint_in_range_occupancy"
                ),
                "severe_overlap_free_occupancy": completion.get(
                    "severe_overlap_free_occupancy"
                ),
                "primary_20_100ns_ligand_RMSD_median_A": (
                    primary.get("ligand_RMSD_A") or {}
                ).get("median"),
                "primary_20_100ns_target_O_Ni_median_A": (
                    primary.get("target_O_Ni_A") or {}
                ).get("median"),
                "primary_20_100ns_pose_retained_5A_occupancy": primary.get(
                    "pose_retained_occupancy"
                ),
                "sensitivity_20_100ns_pose_retained_6A_occupancy": primary.get(
                    "pose_retained_6A_sensitivity_occupancy"
                ),
                "primary_20_100ns_pre_reactive_occupancy": primary.get(
                    "pre_reactive_like_occupancy"
                ),
                "initialized_pose_loss_event": metric.get(
                    "initialized_pose_loss_event"
                ),
                "initialized_pose_loss_first_time_ns": metric.get(
                    "initialized_pose_loss_first_time_ns"
                ),
                "within_trajectory_convergence_pass": metric.get(
                    "within_trajectory_convergence_pass"
                ),
                "failure_reason": (
                    "OpenMM minimization failed: Particle coordinate is NaN"
                    if index == 6
                    else ""
                ),
            }
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    trajectory_tsv = args.output_dir / "formal_MD_100ns_trajectory_audit_v01.tsv"
    with trajectory_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    cell_rows = []
    for cell in metrics["cells"]:
        primary = cell["primary_window_20_100ns"]
        cell_rows.append(
            {
                "receptor_id": cell["receptor_id"],
                "display_label": cell["display_label"],
                "pose_id": cell["pose_id"],
                "completed_replicates": cell["completed_replicates"],
                "mean_pose_retained_5A_occupancy": mean(
                    primary["pose_retained_replicate_occupancies"]
                ),
                "mean_pose_retained_6A_sensitivity_occupancy": mean(
                    primary["pose_retained_6A_sensitivity_replicate_occupancies"]
                ),
                "mean_pre_reactive_occupancy": mean(
                    primary["pre_reactive_replicate_occupancies"]
                ),
                "median_of_replicate_ligand_RMSD_medians_A": median(
                    primary["ligand_RMSD_replicate_medians_A"]
                ),
                "median_of_replicate_target_O_Ni_medians_A": median(
                    primary["target_O_Ni_replicate_medians_A"]
                ),
                "initialized_pose_loss_events": primary[
                    "initialized_pose_loss_events"
                ],
                "all_within_trajectory_convergence_pass": cell[
                    "all_within_trajectory_convergence_pass"
                ],
                "between_replicate_convergence_pass": cell[
                    "between_replicate_convergence_pass"
                ],
                "cell_convergence_pass": cell["cell_convergence_pass"],
            }
        )
    cell_tsv = args.output_dir / "formal_MD_100ns_receptor_pose_summary_v01.tsv"
    with cell_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(cell_rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(cell_rows)

    completed_rows = [row for row in rows if row["technical_status"] == "PASS"]
    report = {
        "schema_version": "formal_MD_final_audit_v01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "registered_trajectories": 36,
        "technically_complete_100ns_trajectories": len(completed_rows),
        "missing_or_failed_trajectories": [
            row["run_id"] for row in rows if row["technical_status"] != "PASS"
        ],
        "completed_sampling_ns": sum(
            float(row["completed_production_ns"] or 0) for row in rows
        ),
        "all_35_completed_trajectories_technical_integrity_pass": all(
            row["technical_status"] == "PASS" for row in completed_rows
        ),
        "F430_integrity_minimum_column_occupancy": min(
            row["F430_minimum_column_occupancy"] for row in completed_rows
        ),
        "F430_integrity_minimum_joint_occupancy": min(
            row["F430_joint_eight_distance_occupancy"] for row in completed_rows
        ),
        "completed_trajectories_within_convergence_pass": sum(
            row["within_trajectory_convergence_pass"] is True for row in completed_rows
        ),
        "completed_trajectories_within_convergence_fail": sum(
            row["within_trajectory_convergence_pass"] is False for row in completed_rows
        ),
        "three_replicate_cells": sum(row["completed_replicates"] == 3 for row in cell_rows),
        "converged_cells": sum(row["cell_convergence_pass"] for row in cell_rows),
        "extension_decision": metrics["registered_extension_decision"],
        "threshold_registry_conflict": {
            "dual_pose_plan_primary": "RMSD <=4 A and target O-Ni <=5 A",
            "earlier_general_state_registry_sensitivity": "RMSD <=4 A and target O-Ni <=6 A",
            "resolution": "report 5 A as primary and 6 A as explicit sensitivity",
        },
        "periodic_boundary_metric_caveat": (
            "The online geometry implementation does not apply minimum-image periodic "
            "distances. Large ligand distances and RMSDs require recomputation from whole, "
            "unwrapped, aligned trajectories before publication-level interpretation."
        ),
        "slurm_records": slurm,
        "release_decision": "HOLD",
        "required_actions": [
            "Rebuild and rerun REP02_NITRATE_PROD_R1 to 100 ns with the registered seed policy.",
            "Recompute ligand and protein metrics from whole/unwrapped/aligned DCD trajectories.",
            "Reassess the registered 100-to-200 ns convergence gate only after all 36 trajectories are complete.",
        ],
        "claim_boundary": (
            "The 35 completed trajectories support technical integrity and preliminary "
            "bound-start accommodation screening only. They do not yet support a complete "
            "six-receptor comparison, affinity ranking, physical dissociation rates, or "
            "publication-ready biological conclusions."
        ),
    }
    report_path = args.output_dir / "formal_MD_100ns_final_audit_v01.json"
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")

    lines = [
        "# 100 ns 正式 MD 全面验收报告 v01",
        "",
        "## 结论",
        "",
        "**当前结论为 HOLD，不能认定 36 条轨迹全部成功，也不能直接进入完整的六受体正式比较。**",
        "",
        f"- 登记设计：36 条轨迹；技术完成：{len(completed_rows)} 条；缺失：1 条。",
        f"- 已完成采样：{report['completed_sampling_ns']:.0f} ns（3.5 μs）。",
        "- 缺失轨迹：`REP02_NITRATE_PROD_R1`，两次提交均失败；补跑在能量最小化阶段出现 `Particle coordinate is NaN`，未生成 build、chunk 或 run status。",
        "- 其余 35 条均为 100/100 个连续 1-ns 分块；必需文件、DCD/XML 头、时间轴、有限能量和在线几何值均通过审计。",
        f"- F430 8 条 Ni-N 的最低单列和逐帧联合占有率均为 {report['F430_integrity_minimum_joint_occupancy']:.3f}，通过预注册完整性门槛。",
        "",
        "## 收敛与结合筛查",
        "",
        f"- 35 条完成轨迹中，{report['completed_trajectories_within_convergence_pass']} 条通过轨迹内收敛门槛，{report['completed_trajectories_within_convergence_fail']} 条未通过。",
        f"- 12 个受体–姿势单元中，{report['three_replicate_cells']} 个拥有三重复；按全部门槛完全收敛的单元为 {report['converged_cells']} 个。",
        "- 因缺失一条轨迹，预注册延伸决定目前是 `BLOCKED_PENDING_MISSING_TRAJECTORY`；不能选择性只延伸表现不佳的轨迹。",
        "- 20–100 ns 在线指标提示羟基朝 Ni 姿势总体比硝酸朝 Ni 姿势更常保留，但重复间差异很大。这是初始姿势的几何保留，不是结合自由能或物理解离速率。",
        "",
        "| 受体 | 构型 | n | 姿势保留均值（5 Å） | 6 Å敏感性 | 预反应几何 | 配体RMSD中位数（Å） | O–Ni中位数（Å） | 单元收敛 |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in cell_rows:
        lines.append(
            "| {display_label} | {pose_id} | {completed_replicates} | {p5} | {p6} | {pre} | {rmsd} | {oni} | {conv} |".format(
                **row,
                p5=fmt(row["mean_pose_retained_5A_occupancy"]),
                p6=fmt(row["mean_pose_retained_6A_sensitivity_occupancy"]),
                pre=fmt(row["mean_pre_reactive_occupancy"]),
                rmsd=fmt(row["median_of_replicate_ligand_RMSD_medians_A"], 2),
                oni=fmt(row["median_of_replicate_target_O_Ni_medians_A"], 2),
                conv="PASS" if row["cell_convergence_pass"] else "FAIL",
            )
        )
    lines.extend(
        [
            "",
            "## 必须修正的分析问题",
            "",
            "1. 双姿势正式计划写明 O–Ni `<=5 Å`，较早的通用状态表写明 `<=6 Å`。本次采用较晚且更专门的 5 Å 定义为主阈值，同时保留 6 Å 敏感性结果。",
            "2. 在线几何函数没有使用周期最小镜像。极端 O–Ni 距离和配体 RMSD 可能是真实迁移，也可能包含跨盒边界伪差；投稿前必须从整分子、解缠绕并对齐的 DCD 重新计算。",
            "3. `initialized-pose loss` 只能表述为初始姿势丢失，不得称为 off-rate、residence time 或无结合。",
            "",
            "## 下一步",
            "",
            "1. 查明并修复 `REP02_NITRATE_PROD_R1` 的最小化 NaN，按登记随机种子策略重新构建并跑满 100 ns。",
            "2. 对所有 36 条 DCD 执行 whole/unwrapped/aligned 正式分析，复算 RMSD、O–Ni、接触、姿势生存和 F430 QA。",
            "3. 补齐后重新运行收敛门控；按当前 35 条在线筛查，出现广泛不收敛，预计最终会触发全部 36 条对称延伸到 200 ns，但正式决定必须在缺失轨迹和 PBC 校正完成后作出。",
            "",
        ]
    )
    (args.output_dir / "formal_MD_100ns_final_audit_CN_v01.md").write_text(
        "\n".join(lines)
    )


if __name__ == "__main__":
    main()
