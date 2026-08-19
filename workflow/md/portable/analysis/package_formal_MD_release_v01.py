#!/usr/bin/env python3
"""Create a lightweight, checksummed final formal-MD audit release bundle."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
from datetime import datetime, timezone
from pathlib import Path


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


def copy_file(source: Path, release: Path, relative: Path) -> Path:
    if not source.exists() or source.stat().st_size == 0:
        raise RuntimeError(f"missing release artifact: {source}")
    destination = release / relative
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)
    return destination


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--job-ids", nargs="+", required=True)
    args = parser.parse_args()

    root = args.root.resolve()
    output = args.output_dir.resolve()
    release = output / "formal_MD_whole_unwrapped_aligned_release_v01"
    if release.exists():
        shutil.rmtree(release)
    release.mkdir(parents=True)
    aggregate = root / "06_MD_refinement/formal_DCD_analysis_whole_unwrapped_aligned_v01/aggregate_v01"
    r1_diag = root / "06_MD_refinement/diagnostics"
    required = [
        (aggregate / "formal_MD_analysis_audit_v01.json", Path("aggregate/formal_MD_analysis_audit_v01.json")),
        (aggregate / "formal_MD_analysis_summary_CN_v01.md", Path("aggregate/formal_MD_analysis_summary_CN_v01.md")),
        (aggregate / "formal_MD_frame_metrics_50ps_v01.tsv", Path("aggregate/formal_MD_frame_metrics_50ps_v01.tsv")),
        (aggregate / "formal_MD_trajectory_summary_v01.tsv", Path("aggregate/formal_MD_trajectory_summary_v01.tsv")),
        (aggregate / "formal_MD_cell_summary_v01.tsv", Path("aggregate/formal_MD_cell_summary_v01.tsv")),
        (aggregate / "formal_MD_pose_survival_v01.tsv", Path("aggregate/formal_MD_pose_survival_v01.tsv")),
        (aggregate / "formal_MD_F430_QA_v01.tsv", Path("aggregate/formal_MD_F430_QA_v01.tsv")),
        (aggregate / "formal_MD_all_residue_contact_occupancy_v01.tsv", Path("aggregate/formal_MD_all_residue_contact_occupancy_v01.tsv")),
        (aggregate / "formal_MD_residue_contact_cell_summary_v01.tsv", Path("aggregate/formal_MD_residue_contact_cell_summary_v01.tsv")),
        (aggregate / "formal_MD_homolog_contact_occupancy_v01.tsv", Path("aggregate/formal_MD_homolog_contact_occupancy_v01.tsv")),
        (aggregate / "formal_MD_homolog_contact_cell_summary_v01.tsv", Path("aggregate/formal_MD_homolog_contact_cell_summary_v01.tsv")),
        (aggregate / "formal_MD_source_DCD_provenance_v01.tsv", Path("aggregate/formal_MD_source_DCD_provenance_v01.tsv")),
        (aggregate / "formal_MD_convergence_decision_v01.json", Path("aggregate/formal_MD_convergence_decision_v01.json")),
        (aggregate / "formal_aligned_DCD_output_audit_v01.json", Path("aggregate/formal_aligned_DCD_output_audit_v01.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_build_reproducibility_v02/build_reproducibility_gate_v02.json", Path("REP02_R1/build_reproducibility_gate_v02.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_build_reproducibility_v02/independent_build_A_v02.json", Path("REP02_R1/independent_build_A_v02.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_build_reproducibility_v02/independent_build_B_v02.json", Path("REP02_R1/independent_build_B_v02.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_strict_CPU_v01/strict_minimization_diagnostic_v01.json", Path("REP02_R1/strict_CPU_diagnostic_v01.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_strict_CUDA_v01/strict_minimization_diagnostic_v01.json", Path("REP02_R1/strict_CUDA_diagnostic_v01.json")),
        (r1_diag / "REP02_NITRATE_PROD_R1_100ns_remediation_v02/REP02_NITRATE_R1_100ns_remediation_audit_v02.json", Path("REP02_R1/REP02_NITRATE_R1_100ns_remediation_audit_v02.json")),
        (root / "06_MD_refinement/server/REP02_NITRATE_R1_remediation_evidence_v02/REP02_NITRATE_R1_NaN_root_cause_and_remediation_CN_v02.md", Path("REP02_R1/REP02_NITRATE_R1_NaN_root_cause_and_remediation_CN_v02.md")),
        (root / "06_MD_refinement/server/REP02_NITRATE_R1_remediation_evidence_v02/REP02_NITRATE_R1_NaN_root_cause_evidence_v02.json", Path("REP02_R1/REP02_NITRATE_R1_NaN_root_cause_evidence_v02.json")),
        (root / "06_MD_refinement/server/REP02_NITRATE_R1_minimization_remediation_protocol_v02.tsv", Path("protocols/REP02_NITRATE_R1_minimization_remediation_protocol_v02.tsv")),
        (root / "06_MD_refinement/server/formal_DCD_whole_unwrapped_aligned_analysis_protocol_v01.tsv", Path("protocols/formal_DCD_whole_unwrapped_aligned_analysis_protocol_v01.tsv")),
        (root / "06_MD_refinement/source_data/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv", Path("protocols/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv")),
        (root / "04_tables/figure_source_data/Figure7/pocket_residue_homology_map_v02.tsv", Path("protocols/pocket_residue_homology_map_v02.tsv")),
    ]
    copied = [copy_file(source, release, relative) for source, relative in required]
    script_paths = [
        root / "scripts/run_dual_pose_formal_production_GAFF2_v03.py",
        root / "scripts/analyze_formal_DCD_whole_unwrapped_aligned_v01.py",
        root / "scripts/aggregate_formal_DCD_analysis_v01.py",
        root / "06_MD_refinement/server/audit_REP02_NITRATE_R1_build_reproducibility_v02.py",
        root / "06_MD_refinement/server/audit_REP02_NITRATE_R1_100ns_remediation_v02.py",
        root / "06_MD_refinement/server/audit_aligned_DCD_outputs_v01.py",
    ]
    copied.extend(copy_file(path, release, Path("scripts") / path.name) for path in script_paths)

    final_audit = json.loads((aggregate / "formal_MD_analysis_audit_v01.json").read_text(encoding="utf-8"))
    if final_audit.get("release_status") != "FINAL_36_OF_36":
        raise RuntimeError("refusing to package a non-final aggregate")
    if (
        final_audit.get("verified_source_DCD_chunks") != 3600
        or final_audit.get("production_source_DCD_hash_verification_pass") is not True
    ):
        raise RuntimeError("refusing to package without complete source-DCD provenance")
    dcd_audit = json.loads((aggregate / "formal_aligned_DCD_output_audit_v01.json").read_text(encoding="utf-8"))
    if (
        dcd_audit.get("verified_aligned_DCDs") != 36
        or dcd_audit.get("verified_source_DCD_chunks") != 3600
        or dcd_audit.get("production_source_DCD_hash_verification_pass") is not True
        or dcd_audit.get("all_verified_pass") is not True
    ):
        raise RuntimeError("refusing to package without 36 passing aligned DCDs")

    sacct = subprocess.run(
        [
            "sacct",
            "-j",
            ",".join(args.job_ids),
            "--format=JobID,JobName%32,Partition,State,ExitCode,Elapsed,NodeList",
            "-X",
            "--parsable2",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    slurm_path = release / "audit/slurm_final_chain_v01.tsv"
    slurm_path.parent.mkdir(parents=True, exist_ok=True)
    slurm_path.write_text(sacct.stdout, encoding="utf-8")
    copied.append(slurm_path)

    hashes = {
        str(path.relative_to(release)): {"bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in sorted(copied)
    }
    manifest = {
        "schema_version": "formal-MD-whole-unwrapped-aligned-release-v01",
        "timestamp_utc": utc_now(),
        "release_status": "FINAL_36_OF_36",
        "registered_trajectories": 36,
        "verified_frames": 72000,
        "job_ids": args.job_ids,
        "artifact_sha256": hashes,
        "claim_boundary": "Initialized-pose dynamic accommodation and survival; not affinity or physical off-rate.",
    }
    manifest_path = release / "RELEASE_MANIFEST_v01.json"
    atomic_json(manifest_path, manifest)

    tar_path = output / "formal_MD_whole_unwrapped_aligned_release_v01.tar.gz"
    temporary_tar = tar_path.with_name(tar_path.name + ".tmp")
    with tarfile.open(temporary_tar, "w:gz") as archive:
        archive.add(release, arcname=release.name)
    os.replace(temporary_tar, tar_path)
    checksum_path = tar_path.with_suffix(tar_path.suffix + ".sha256")
    checksum_path.write_text(f"{sha256(tar_path)}  {tar_path.name}\n", encoding="ascii")
    print(json.dumps({
        "release_status": "FINAL_36_OF_36",
        "artifacts": len(hashes),
        "tar": str(tar_path),
        "tar_sha256": sha256(tar_path),
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
