#!/usr/bin/env python3
"""Read-only completion and trajectory-integrity audit for formal MD array tasks."""

import argparse
import csv
import gzip
import json
import math
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path


REQUIRED_CHUNK_FILES = (
    "chunk_complete_v01.json",
    "end_checkpoint_v01.chk",
    "end_state_v01.xml.gz",
    "full_system_1ns_v01.dcd",
    "online_metrics_10ps_v01.tsv",
    "solute_50ps_v01.dcd",
)
HASHED_ARTIFACTS = REQUIRED_CHUNK_FILES[1:]
NI_N_COLUMNS = tuple(
    f"{site}_Ni_{nitrogen}_A"
    for site in ("site1_H700", "site2_I800")
    for nitrogen in ("N1", "N2", "N3", "N6")
)
OVERLAP_COLUMNS = (
    "ligand_protein_heavy_min_A",
    "site1_H700_protein_F430_heavy_min_A",
    "site2_I800_protein_F430_heavy_min_A",
)
IDENTITY_COLUMNS = {
    "run_id",
    "chunk_index",
    "production_time_ps",
    "potential_energy_kJ_mol",
}
FATAL_LOG_PATTERN = re.compile(
    r"traceback|cuda_error|exception|segmentation fault|killed|non-finite|\berror\b",
    re.IGNORECASE,
)


def parse_indices(value):
    indices = []
    for token in value.split(","):
        token = token.strip()
        if not token:
            continue
        if "-" in token:
            start, end = (int(part) for part in token.split("-", 1))
            indices.extend(range(start, end + 1))
        else:
            indices.append(int(token))
    if not indices or len(indices) != len(set(indices)):
        raise ValueError("array indices must be non-empty and unique")
    return sorted(indices)


def load_manifest_runs(manifest_path, indices):
    with manifest_path.open(newline="") as handle:
        rows = {
            int(row["array_index"]): row
            for row in csv.DictReader(handle, delimiter="\t")
        }
    missing = [index for index in indices if index not in rows]
    if missing:
        raise RuntimeError(f"manifest lacks array indices: {missing}")
    return [(index, rows[index]["run_id"]) for index in indices]


def slurm_records(array_job_id, indices):
    task_ids = [f"{array_job_id}_{index}" for index in indices]
    command = [
        "sacct",
        "-X",
        "-j",
        ",".join(task_ids),
        "-o",
        "JobID,State,ExitCode,Elapsed,Start,End,NodeList",
        "-n",
        "-P",
    ]
    output = subprocess.check_output(command, text=True)
    records = {}
    fields = ("job_id", "state", "exit_code", "elapsed", "start", "end", "node_list")
    for line in output.splitlines():
        values = line.split("|")
        if len(values) != len(fields):
            continue
        record = dict(zip(fields, values))
        if record["job_id"] in task_ids:
            records[record["job_id"]] = record
    return records


def inspect_log(path):
    if not path.exists():
        return {"exists": False}
    text = path.read_text(errors="replace")
    lines = text.splitlines()
    matches = [line for line in lines if FATAL_LOG_PATTERN.search(line)]
    return {
        "exists": True,
        "size_bytes": path.stat().st_size,
        "fatal_pattern_match_count": len(matches),
        "fatal_pattern_matches": matches[:20],
        "tail": lines[-8:],
    }


def dcd_header_ok(path):
    try:
        with path.open("rb") as handle:
            header = handle.read(8)
        return len(header) == 8 and header[4:8] in (b"CORD", b"VELD")
    except OSError:
        return False


def state_xml_ok(path):
    try:
        with gzip.open(path, "rb") as handle:
            prefix = handle.read(4096)
        return b"<State" in prefix or b"<state" in prefix
    except (OSError, EOFError):
        return False


def finite_float(raw):
    try:
        value = float(raw)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def audit_run(root, log_root, log_prefix, task_id, run_id, slurm_record):
    run_dir = root / "results" / run_id
    status_path = run_dir / "run_status_v01.json"
    status = json.loads(status_path.read_text()) if status_path.exists() else None
    chunk_dirs = sorted(
        path
        for path in (run_dir / "chunks").glob("chunk_[0-9][0-9][0-9][0-9]")
        if path.is_dir()
    )
    indices = [int(path.name.split("_")[1]) for path in chunk_dirs]
    missing_files = []
    zero_byte_files = []
    file_sizes = {name: [] for name in REQUIRED_CHUNK_FILES}
    dcd_header_errors = []
    state_xml_errors = []
    chunk_json_errors = []
    metric_header = None
    geometry_columns = None
    metric_rows = 0
    per_chunk_rows = {}
    finite_energy_rows = 0
    expected_empty_energy_rows = 0
    energy_schedule_errors = []
    nonfinite_values = []
    identity_errors = []
    time_errors = []
    ni_in_range = {column: 0 for column in NI_N_COLUMNS}
    ni_min = {column: math.inf for column in NI_N_COLUMNS}
    ni_max = {column: -math.inf for column in NI_N_COLUMNS}
    joint_ni_in_range = 0
    overlap_min = {column: math.inf for column in OVERLAP_COLUMNS}
    overlap_ok_rows = 0

    for chunk_dir in chunk_dirs:
        index = int(chunk_dir.name.split("_")[1])
        for name in REQUIRED_CHUNK_FILES:
            path = chunk_dir / name
            if not path.exists():
                missing_files.append(f"{chunk_dir.name}/{name}")
                continue
            size = path.stat().st_size
            file_sizes[name].append(size)
            if size == 0:
                zero_byte_files.append(f"{chunk_dir.name}/{name}")
        for dcd_name in ("full_system_1ns_v01.dcd", "solute_50ps_v01.dcd"):
            path = chunk_dir / dcd_name
            if path.exists() and not dcd_header_ok(path):
                dcd_header_errors.append(f"{chunk_dir.name}/{dcd_name}")
        state_path = chunk_dir / "end_state_v01.xml.gz"
        if state_path.exists() and not state_xml_ok(state_path):
            state_xml_errors.append(f"{chunk_dir.name}/{state_path.name}")

        complete_path = chunk_dir / "chunk_complete_v01.json"
        if complete_path.exists():
            try:
                complete = json.loads(complete_path.read_text())
                if complete.get("run_id") != run_id:
                    chunk_json_errors.append(f"{chunk_dir.name}:run_id")
                if complete.get("chunk_index") != index:
                    chunk_json_errors.append(f"{chunk_dir.name}:chunk_index")
                completed_ns = finite_float(complete.get("completed_production_ns"))
                if completed_ns is None or abs(completed_ns - index) > 1e-8:
                    chunk_json_errors.append(f"{chunk_dir.name}:completed_ns")
                hashes = complete.get("artifact_sha256", {})
                if sorted(hashes) != sorted(HASHED_ARTIFACTS):
                    chunk_json_errors.append(f"{chunk_dir.name}:artifact_hash_keys")
                if any(
                    not re.fullmatch(r"[0-9a-f]{64}", str(hashes.get(name, "")))
                    for name in HASHED_ARTIFACTS
                ):
                    chunk_json_errors.append(f"{chunk_dir.name}:artifact_hash_value")
            except (OSError, ValueError, TypeError) as exc:
                chunk_json_errors.append(f"{chunk_dir.name}:json:{type(exc).__name__}")

        metrics_path = chunk_dir / "online_metrics_10ps_v01.tsv"
        if not metrics_path.exists():
            continue
        with metrics_path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if metric_header is None:
                metric_header = reader.fieldnames
                geometry_columns = [
                    column for column in metric_header if column not in IDENTITY_COLUMNS
                ]
            elif reader.fieldnames != metric_header:
                identity_errors.append(f"{chunk_dir.name}:header")
            chunk_rows = 0
            for local_row, row in enumerate(reader, start=1):
                chunk_rows += 1
                metric_rows += 1
                if row.get("run_id") != run_id:
                    identity_errors.append(f"{chunk_dir.name}:{local_row}:run_id")
                if row.get("chunk_index") != str(index):
                    identity_errors.append(f"{chunk_dir.name}:{local_row}:chunk_index")

                observed_time = finite_float(row.get("production_time_ps"))
                expected_time = (index - 1) * 1000.0 + local_row * 10.0
                if observed_time is None or abs(observed_time - expected_time) > 1e-6:
                    time_errors.append(f"{chunk_dir.name}:{local_row}")

                energy = row.get("potential_energy_kJ_mol", "")
                energy_expected = local_row % 10 == 0
                if energy_expected:
                    value = finite_float(energy)
                    if value is None:
                        energy_schedule_errors.append(f"{chunk_dir.name}:{local_row}")
                    else:
                        finite_energy_rows += 1
                elif energy:
                    energy_schedule_errors.append(f"{chunk_dir.name}:{local_row}:unexpected")
                else:
                    expected_empty_energy_rows += 1

                values = {}
                for column in geometry_columns or ():
                    value = finite_float(row.get(column))
                    if value is None:
                        nonfinite_values.append(f"{chunk_dir.name}:{local_row}:{column}")
                    else:
                        values[column] = value

                frame_joint = True
                for column in NI_N_COLUMNS:
                    value = values.get(column)
                    if value is None:
                        frame_joint = False
                        continue
                    ni_min[column] = min(ni_min[column], value)
                    ni_max[column] = max(ni_max[column], value)
                    if 1.75 <= value <= 2.35:
                        ni_in_range[column] += 1
                    else:
                        frame_joint = False
                if frame_joint:
                    joint_ni_in_range += 1

                overlap_frame = True
                for column in OVERLAP_COLUMNS:
                    value = values.get(column)
                    if value is None:
                        overlap_frame = False
                        continue
                    overlap_min[column] = min(overlap_min[column], value)
                    if value < 1.20:
                        overlap_frame = False
                if overlap_frame:
                    overlap_ok_rows += 1
            per_chunk_rows[index] = chunk_rows

    occupancies = {
        column: ni_in_range[column] / metric_rows if metric_rows else None
        for column in NI_N_COLUMNS
    }
    logs = {
        stream: inspect_log(log_root / f"{log_prefix}.{task_id}.{stream}")
        for stream in ("out", "err")
    }
    result = {
        "slurm": slurm_record,
        "run_id": run_id,
        "run_status": status,
        "chunk_count": len(chunk_dirs),
        "chunk_indices_exact_1_to_100": indices == list(range(1, 101)),
        "missing_required_files": missing_files,
        "zero_byte_required_files": zero_byte_files,
        "file_counts": {name: len(values) for name, values in file_sizes.items()},
        "file_size_min_max_bytes": {
            name: [min(values), max(values)] if values else None
            for name, values in file_sizes.items()
        },
        "DCD_header_error_count": len(dcd_header_errors),
        "DCD_header_errors": dcd_header_errors[:40],
        "state_XML_error_count": len(state_xml_errors),
        "state_XML_errors": state_xml_errors[:40],
        "chunk_JSON_error_count": len(chunk_json_errors),
        "chunk_JSON_errors": chunk_json_errors[:40],
        "artifact_SHA256_records_complete": not chunk_json_errors,
        "artifact_SHA256_payloads_recomputed": False,
        "online_metric_rows": metric_rows,
        "per_chunk_metric_rows_all_100": (
            len(per_chunk_rows) == 100
            and all(rows == 100 for rows in per_chunk_rows.values())
        ),
        "potential_energy_finite_rows_at_100ps": finite_energy_rows,
        "potential_energy_empty_rows_between_100ps_checkpoints": expected_empty_energy_rows,
        "energy_schedule_error_count": len(energy_schedule_errors),
        "nonfinite_or_empty_geometry_value_count": len(nonfinite_values),
        "nonfinite_or_empty_geometry_examples": nonfinite_values[:40],
        "identity_error_count": len(identity_errors),
        "time_sequence_error_count": len(time_errors),
        "F430_Ni_N_in_range_occupancy_by_column": occupancies,
        "F430_Ni_N_min_max_A_by_column": {
            column: [ni_min[column], ni_max[column]] for column in NI_N_COLUMNS
        },
        "F430_Ni_N_minimum_column_occupancy": (
            min(occupancies.values()) if metric_rows else None
        ),
        "F430_all_eight_joint_in_range_occupancy": (
            joint_ni_in_range / metric_rows if metric_rows else None
        ),
        "severe_overlap_free_occupancy": (
            overlap_ok_rows / metric_rows if metric_rows else None
        ),
        "severe_overlap_metric_min_A": overlap_min,
        "logs": logs,
    }
    result["technical_integrity_pass"] = all(
        (
            slurm_record is not None,
            slurm_record.get("state") == "COMPLETED" if slurm_record else False,
            slurm_record.get("exit_code") == "0:0" if slurm_record else False,
            status is not None,
            status.get("status") == "TARGET_COMPLETE" if status else False,
            status.get("completed_chunks") == 100 if status else False,
            abs(float(status.get("completed_production_ns", -1)) - 100.0) < 1e-8
            if status
            else False,
            indices == list(range(1, 101)),
            not missing_files,
            not zero_byte_files,
            not dcd_header_errors,
            not state_xml_errors,
            not chunk_json_errors,
            metric_rows == 10000,
            result["per_chunk_metric_rows_all_100"],
            finite_energy_rows == 1000,
            expected_empty_energy_rows == 9000,
            not energy_schedule_errors,
            not nonfinite_values,
            not identity_errors,
            not time_errors,
            result["F430_Ni_N_minimum_column_occupancy"] >= 0.99
            if metric_rows
            else False,
            result["severe_overlap_free_occupancy"] == 1.0
            if metric_rows
            else False,
            all(logs[stream].get("exists") for stream in ("out", "err")),
            all(
                logs[stream].get("fatal_pattern_match_count") == 0
                for stream in ("out", "err")
            ),
        )
    )
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--log-root", required=True, type=Path)
    parser.add_argument("--log-prefix", default="dual_pose_GAFF2_QMfit")
    parser.add_argument("--array-job-id", required=True)
    parser.add_argument("--array-indices", required=True)
    parser.add_argument("--output", default="-")
    args = parser.parse_args()

    indices = parse_indices(args.array_indices)
    manifest_runs = load_manifest_runs(args.manifest, indices)
    records = slurm_records(args.array_job_id, indices)
    runs = []
    for index, run_id in manifest_runs:
        task_id = f"{args.array_job_id}_{index}"
        runs.append(
            audit_run(
                args.root,
                args.log_root,
                args.log_prefix,
                task_id,
                run_id,
                records.get(task_id),
            )
        )

    result = {
        "schema_version": "formal_md_completion_audit_v01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "audit_scope": "read-only formal 100 ns completion and preliminary trajectory integrity",
        "array_job_id": args.array_job_id,
        "array_indices": indices,
        "integrity_thresholds": {
            "F430_Ni_N_min_A": 1.75,
            "F430_Ni_N_max_A": 2.35,
            "F430_Ni_N_minimum_column_occupancy": 0.99,
            "severe_overlap_min_A": 1.20,
        },
        "runs": runs,
        "total_completed_production_ns": sum(
            float(run["run_status"]["completed_production_ns"])
            for run in runs
            if run["run_status"]
        ),
        "all_runs_technical_integrity_pass": all(
            run["technical_integrity_pass"] for run in runs
        ),
        "claim_boundary": (
            "This audit establishes scheduler completion, file/metric continuity, and "
            "preliminary F430 geometry integrity only. It does not establish ligand-binding "
            "differences or cross-receptor biological conclusions."
        ),
    }
    payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output == "-":
        print(payload, end="")
    else:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(payload)


if __name__ == "__main__":
    main()
