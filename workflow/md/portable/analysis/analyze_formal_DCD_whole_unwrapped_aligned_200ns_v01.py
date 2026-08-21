#!/usr/bin/env python3
"""Formal 200-ns analysis of whole, unwrapped and aligned solute DCDs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import mdtraj as md
import numpy as np
from mdtraj.formats import DCDTrajectoryFile
from openmm import XmlSerializer, unit
from openmm.app import PDBFile


SOLVENT_NAMES = {"HOH", "WAT", "TIP3", "NA", "CL", "Na+", "Cl-"}
POSE_TARGET_ATOMS = {"NITRATE": ("O7", "O8"), "HYDROXYL": ("O3",)}
NI_N_NAMES = ("N1", "N2", "N3", "N6")
POSE_THRESHOLDS = {
    "primary_4A_5A": (4.0, 5.0),
    "sensitivity_3A_5A": (3.0, 5.0),
    "sensitivity_4A_6A": (4.0, 6.0),
    "sensitivity_5A_8A": (5.0, 8.0),
}
CONTACT_CUTOFFS_A = (4.0, 5.0)
WINDOWS_NS = {
    "primary_20_200": (20.0, 200.0),
    "extension_100_200": (100.0, 200.0),
    "original_20_100": (20.0, 100.0),
    "sensitivity_10_200": (10.0, 200.0),
    "sensitivity_30_200": (30.0, 200.0),
}
CONTACT_WINDOWS_NS = {
    "primary_20_200ns": (20.0, 200.0),
    "extension_100_200ns": (100.0, 200.0),
}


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


def atomic_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty TSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 36 or len({row["run_id"] for row in rows}) != 36:
        raise RuntimeError("formal manifest must contain 36 unique trajectories")
    if any(row["analysis_inclusion"] != "INCLUDE_ALL_PREREGISTERED_RUNS" for row in rows):
        raise RuntimeError("manifest contains a selective analysis policy")
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-index", type=int, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--production-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--homology-map", type=Path, required=True)
    parser.add_argument("--protocol", type=Path, required=True)
    parser.add_argument("--write-aligned-dcd", action="store_true")
    parser.add_argument("--max-chunks", type=int, default=200)
    args = parser.parse_args()
    if not 0 <= args.run_index < 36:
        parser.error("--run-index must be in 0..35")
    if not 1 <= args.max_chunks <= 200:
        parser.error("--max-chunks must be in 1..200")
    return args


def residue_key(residue) -> tuple[str, str, str]:
    return residue.chain.chain_id, str(residue.resSeq), residue.name


def atom_groups(topology: md.Topology) -> dict[str, object]:
    ligand_residues = [residue for residue in topology.residues if residue.name == "3NP"]
    if len(ligand_residues) != 1:
        raise RuntimeError(f"expected one 3NP residue, observed {len(ligand_residues)}")
    ligand = ligand_residues[0]
    f430_residues = [residue for residue in topology.residues if residue.name == "F43"]
    if len(f430_residues) != 2:
        raise RuntimeError(f"expected two F430 residues, observed {len(f430_residues)}")
    f430 = {
        "site1_H700": f430_residues[0],
        "site2_I800": f430_residues[1],
    }

    protein_residues = [
        residue for residue in topology.residues
        if residue.name not in SOLVENT_NAMES
        and residue.name not in {"F43", "3NP"}
    ]
    protein_residue_set = set(protein_residues)
    backbone = np.asarray([
        atom.index for atom in topology.atoms
        if atom.residue in protein_residue_set and atom.name in {"N", "CA", "C", "O"}
        and atom.element is not None and atom.element.symbol != "H"
    ], dtype=int)
    ligand_heavy = np.asarray([
        atom.index for atom in ligand.atoms
        if atom.element is not None and atom.element.symbol != "H"
    ], dtype=int)
    return {
        "ligand_residue": ligand,
        "ligand_by_name": {atom.name: atom.index for atom in ligand.atoms},
        "ligand_heavy": ligand_heavy,
        "protein_residues": protein_residues,
        "backbone": backbone,
        "f430": {
            label: {
                "residue": residue,
                "by_name": {atom.name: atom.index for atom in residue.atoms},
                "heavy": np.asarray([
                    atom.index for atom in residue.atoms
                    if atom.element is not None and atom.element.symbol != "H"
                ], dtype=int),
            }
            for label, residue in f430.items()
        },
        "molecules": [np.asarray(sorted(atom.index for atom in molecule), dtype=int) for molecule in topology.find_molecules()],
    }


def load_reference(topology_path: Path, state_path: Path) -> tuple[md.Trajectory, np.ndarray]:
    with gzip.open(topology_path, "rt", encoding="ascii") as handle:
        pdb = PDBFile(handle)
    with gzip.open(state_path, "rt", encoding="utf-8") as handle:
        state = XmlSerializer.deserialize(handle.read())
    solute_indices = [
        atom.index for atom in pdb.topology.atoms()
        if atom.residue.name not in SOLVENT_NAMES
    ]
    all_positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    reference_nm = np.asarray(all_positions, dtype=np.float32)[solute_indices]
    topology = md.Topology.from_openmm(pdb.topology).subset(solute_indices)
    box = np.asarray(
        state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer),
        dtype=np.float32,
    )
    reference = md.Trajectory(reference_nm[np.newaxis, :, :], topology)
    reference.unitcell_vectors = box[np.newaxis, :, :]
    return reference, box


def kabsch_transform(mobile: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mobile_center = mobile.mean(axis=0)
    reference_center = reference.mean(axis=0)
    covariance = (mobile - mobile_center).T @ (reference - reference_center)
    left, _, right_t = np.linalg.svd(covariance)
    rotation = left @ right_t
    if np.linalg.det(rotation) < 0:
        left[:, -1] *= -1
        rotation = left @ right_t
    return rotation, mobile_center, reference_center


def aligned_rmsd_A(reference_alignment: np.ndarray, mobile_alignment: np.ndarray, reference_measure: np.ndarray, mobile_measure: np.ndarray) -> float:
    rotation, mobile_center, reference_center = kabsch_transform(mobile_alignment, reference_alignment)
    transformed = (mobile_measure - mobile_center) @ rotation + reference_center
    return 10.0 * float(np.sqrt(np.mean(np.sum((transformed - reference_measure) ** 2, axis=1))))


def nearest_lattice_shift(delta: np.ndarray, box: np.ndarray) -> np.ndarray:
    fractional = delta @ np.linalg.inv(box)
    return np.rint(fractional) @ box


def assemble_and_unwrap(
    xyz: np.ndarray,
    boxes: np.ndarray,
    reference_xyz: np.ndarray,
    groups: dict[str, object],
    previous_centres: list[np.ndarray] | None,
) -> tuple[np.ndarray, list[np.ndarray]]:
    output = xyz.copy()
    centres = []
    for molecule_index, indices in enumerate(groups["molecules"]):
        centre = output[:, indices, :].mean(axis=1)
        reference_centre = reference_xyz[indices].mean(axis=0)
        target = reference_centre if previous_centres is None else previous_centres[molecule_index]
        for frame_index in range(len(output)):
            delta = centre[frame_index] - target
            shift = nearest_lattice_shift(delta, boxes[frame_index])
            output[frame_index, indices, :] -= shift
            centre[frame_index] -= shift
            target = centre[frame_index]
        centres.append(centre[-1].copy())
    return output, centres


def longest_false_event(time_ns: np.ndarray, retained: np.ndarray, required_ns: float = 1.0) -> tuple[float | None, float]:
    if not len(time_ns):
        return None, 0.0
    dt = float(np.median(np.diff(time_ns))) if len(time_ns) > 1 else 0.05
    event_time = None
    longest = 0.0
    start = None
    for index, value in enumerate(retained):
        if not value and start is None:
            start = index
        if value and start is not None:
            duration = (index - start) * dt
            longest = max(longest, duration)
            if event_time is None and duration >= required_ns:
                event_time = float(time_ns[start] + required_ns)
            start = None
    if start is not None:
        duration = (len(retained) - start) * dt
        longest = max(longest, duration)
        if event_time is None and duration >= required_ns:
            event_time = float(time_ns[start] + required_ns)
    return event_time, longest


def load_homology_labels(path: Path, receptor_id: str) -> dict[tuple[str, str, str], str]:
    labels = {}
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["receptor_id"] == receptor_id:
                key = (row["matched_chain"], str(int(row["matched_resid"])), row["matched_resname"])
                labels[key] = f"{row['site_residue_group']}|{row['matched_label']}"
    return labels


def main() -> int:
    args = parse_args()
    manifest = read_manifest(args.manifest)
    manifest_row = manifest[args.run_index]
    run_id = manifest_row["run_id"]
    run_dir = args.production_root / run_id
    output_dir = args.output_root / "per_run" / run_id
    topology_path = run_dir / "build/formal_solute_topology_v01.pdb.gz"
    state_path = run_dir / "build/formal_analysis_reference_state_v01.xml.gz"
    complete_path = run_dir / "run_status_v01.json"
    if not all(path.exists() and path.stat().st_size > 0 for path in (topology_path, state_path, complete_path)):
        raise RuntimeError(f"{run_id} is not ready for formal DCD analysis")
    status = json.loads(complete_path.read_text(encoding="utf-8"))
    if (
        status.get("status") != "TARGET_COMPLETE"
        or float(status.get("completed_production_ns", 0)) < args.max_chunks
    ):
        raise RuntimeError(f"{run_id} has not completed {args.max_chunks} ns")

    all_dcds = sorted(run_dir.glob("chunks/chunk_*/solute_50ps_v01.dcd"))
    if len(all_dcds) != 200:
        raise RuntimeError(f"{run_id} has {len(all_dcds)} solute DCD chunks, expected 200")
    dcds = all_dcds[:args.max_chunks]
    source_dcd_rows: list[dict[str, object]] = []
    for chunk_index, dcd_path in enumerate(dcds, start=1):
        expected_chunk_name = f"chunk_{chunk_index:04d}"
        if dcd_path.parent.name != expected_chunk_name:
            raise RuntimeError(
                f"{run_id}: source DCD order mismatch at {dcd_path.parent.name}; "
                f"expected {expected_chunk_name}"
            )
        chunk_marker_path = dcd_path.parent / "chunk_complete_v01.json"
        if not chunk_marker_path.exists() or chunk_marker_path.stat().st_size == 0:
            raise RuntimeError(f"{run_id}: missing source marker for {expected_chunk_name}")
        chunk_marker = json.loads(chunk_marker_path.read_text(encoding="utf-8"))
        expected_dcd_hash = chunk_marker.get("artifact_sha256", {}).get(dcd_path.name)
        observed_dcd_hash = sha256(dcd_path)
        if not (
            chunk_marker.get("run_id") == run_id
            and int(chunk_marker.get("chunk_index", -1)) == chunk_index
            and float(chunk_marker.get("completed_production_ns", -1.0)) == float(chunk_index)
            and expected_dcd_hash == observed_dcd_hash
        ):
            raise RuntimeError(f"{run_id}: source provenance mismatch for {expected_chunk_name}")
        source_dcd_rows.append({
            "run_id": run_id,
            "chunk_index": chunk_index,
            "completed_production_ns": float(chunk_marker["completed_production_ns"]),
            "source_DCD_relative_path": str(dcd_path.relative_to(run_dir)),
            "source_DCD_bytes": dcd_path.stat().st_size,
            "source_DCD_sha256": observed_dcd_hash,
            "chunk_marker_relative_path": str(chunk_marker_path.relative_to(run_dir)),
            "chunk_marker_sha256": sha256(chunk_marker_path),
            "production_marker_DCD_hash_match": True,
        })
    reference, _ = load_reference(topology_path, state_path)
    topology = reference.topology
    groups = atom_groups(topology)
    reference.make_molecules_whole(inplace=True)
    ref_xyz = reference.xyz[0].copy()
    homology_labels = load_homology_labels(
        args.homology_map, manifest_row["receptor_id"]
    )

    residue_meta = []
    contact_residues = []
    for residue in groups["protein_residues"]:
        indices = np.asarray([atom.index for atom in residue.atoms if atom.element is not None and atom.element.symbol != "H"], dtype=int)
        if len(indices):
            key = residue_key(residue)
            residue_meta.append((key, homology_labels.get(key, "")))
            contact_residues.append(residue)
    ligand_residue_index = groups["ligand_residue"].index
    contact_pairs = np.asarray(
        [[ligand_residue_index, residue.index] for residue in contact_residues],
        dtype=int,
    )

    ligand_by_name = groups["ligand_by_name"]
    site1 = groups["f430"]["site1_H700"]
    target_indices = [
        ligand_by_name[name]
        for name in POSE_TARGET_ATOMS[manifest_row["pose_id"]]
    ]
    ni_index = site1["by_name"]["NI"]
    frame_rows: list[dict[str, object]] = []
    contact_counts = {
        label: {
            cutoff: np.zeros(len(residue_meta), dtype=int)
            for cutoff in CONTACT_CUTOFFS_A
        }
        for label in CONTACT_WINDOWS_NS
    }
    window_frame_counts = {label: 0 for label in CONTACT_WINDOWS_NS}
    previous_centres = None
    aligned_writer = None
    aligned_path = output_dir / "whole_unwrapped_backbone_aligned_50ps_200ns_v01.dcd"
    if args.write_aligned_dcd:
        output_dir.mkdir(parents=True, exist_ok=True)
        aligned_writer = DCDTrajectoryFile(str(aligned_path) + ".tmp", "w", force_overwrite=True)

    frame_index = 0
    try:
        for dcd_path in dcds:
            trajectory = md.load_dcd(str(dcd_path), top=topology)
            if trajectory.n_frames != 20:
                raise RuntimeError(f"{dcd_path} has {trajectory.n_frames} frames, expected 20")
            if not np.isfinite(trajectory.xyz).all():
                raise RuntimeError(f"{dcd_path} contains non-finite atomic coordinates")
            if trajectory.unitcell_vectors is None or not np.isfinite(trajectory.unitcell_vectors).all():
                raise RuntimeError(f"{dcd_path} lacks finite periodic boxes")
            if np.any(np.linalg.det(trajectory.unitcell_vectors) <= 0.0):
                raise RuntimeError(f"{dcd_path} contains a non-positive periodic-box volume")
            trajectory.make_molecules_whole(inplace=True)
            xyz, previous_centres = assemble_and_unwrap(
                trajectory.xyz,
                trajectory.unitcell_vectors,
                ref_xyz,
                groups,
                previous_centres,
            )
            trajectory.xyz = xyz
            trajectory.superpose(reference, atom_indices=groups["backbone"], parallel=False)
            if not np.isfinite(trajectory.xyz).all():
                raise RuntimeError(f"{dcd_path} became non-finite during PBC/alignment transforms")
            if aligned_writer is not None:
                aligned_writer.write(
                    trajectory.xyz * 10.0,
                )
            contact_distances_A = None
            chunk_times_ns = (np.arange(trajectory.n_frames) + frame_index + 1) * 0.05
            if args.max_chunks == 200 and np.any(chunk_times_ns >= 20.0):
                contact_distances_nm, observed_pairs = md.compute_contacts(
                    trajectory,
                    contacts=contact_pairs,
                    scheme="closest-heavy",
                    ignore_nonprotein=False,
                    periodic=False,
                )
                if not np.array_equal(observed_pairs, contact_pairs):
                    raise RuntimeError("MDTraj changed the registered ligand-residue contact pairs")
                contact_distances_A = contact_distances_nm * 10.0
                if not np.isfinite(contact_distances_A).all():
                    raise RuntimeError(f"{dcd_path} produced non-finite contact distances")
            for local_index in range(trajectory.n_frames):
                frame_index += 1
                time_ns = frame_index * 0.05
                frame = trajectory.xyz[local_index]
                local_rmsd = aligned_rmsd_A(
                    ref_xyz[site1["heavy"]],
                    frame[site1["heavy"]],
                    ref_xyz[groups["ligand_heavy"]],
                    frame[groups["ligand_heavy"]],
                )
                protein_rmsd = 10.0 * float(np.sqrt(np.mean(np.sum((frame[groups["backbone"]] - ref_xyz[groups["backbone"]]) ** 2, axis=1))))
                target_distances = [10.0 * float(np.linalg.norm(frame[index] - frame[ni_index])) for index in target_indices]
                target_oni = min(target_distances)
                values: dict[str, object] = {
                    "run_id": run_id,
                    "receptor_id": manifest_row["receptor_id"],
                    "pose_id": manifest_row["pose_id"],
                    "replicate": int(manifest_row["replicate"]),
                    "frame_index": frame_index,
                    "time_ns": time_ns,
                    "ligand_heavy_RMSD_site1_F430_aligned_A": local_rmsd,
                    "protein_backbone_RMSD_A": protein_rmsd,
                    "registered_target_O_to_site1_Ni_A": target_oni,
                    "pre_reactive_O_Ni_le_4A": target_oni <= 4.0,
                }
                for name, index in ligand_by_name.items():
                    if name in {"O3", "O5", "O7", "O8"}:
                        values[f"{name}_to_site1_Ni_A"] = 10.0 * float(np.linalg.norm(frame[index] - frame[ni_index]))
                for label, (rmsd_cutoff, oni_cutoff) in POSE_THRESHOLDS.items():
                    values[f"pose_retained_{label}"] = local_rmsd <= rmsd_cutoff and target_oni <= oni_cutoff
                f430_joint = True
                for site_label, site in groups["f430"].items():
                    internal = aligned_rmsd_A(ref_xyz[site["heavy"]], frame[site["heavy"]], ref_xyz[site["heavy"]], frame[site["heavy"]])
                    global_rmsd = 10.0 * float(np.sqrt(np.mean(np.sum((frame[site["heavy"]] - ref_xyz[site["heavy"]]) ** 2, axis=1))))
                    values[f"{site_label}_F430_internal_RMSD_A"] = internal
                    values[f"{site_label}_F430_to_backbone_RMSD_A"] = global_rmsd
                    for nitrogen in NI_N_NAMES:
                        distance = 10.0 * float(np.linalg.norm(frame[site["by_name"]["NI"]] - frame[site["by_name"][nitrogen]]))
                        values[f"{site_label}_Ni_{nitrogen}_A"] = distance
                        f430_joint = f430_joint and 1.75 <= distance <= 2.35
                values["dual_F430_Ni_N_joint_integrity"] = f430_joint
                if args.max_chunks == 200 and time_ns >= 20.0:
                    if contact_distances_A is None:
                        raise RuntimeError("missing vectorized contact distances in primary window")
                    distances = contact_distances_A[local_index]
                    for label, (start_ns, end_ns) in CONTACT_WINDOWS_NS.items():
                        if start_ns <= time_ns <= end_ns:
                            window_frame_counts[label] += 1
                            for cutoff in CONTACT_CUTOFFS_A:
                                contact_counts[label][cutoff] += distances <= cutoff
                frame_rows.append(values)
    finally:
        if aligned_writer is not None:
            aligned_writer.close()
    expected_frames = args.max_chunks * 20
    if frame_index != expected_frames:
        raise RuntimeError(f"{run_id} yielded {frame_index} frames, expected {expected_frames}")
    times_end = frame_index * 0.05
    if times_end < 30.0:
        if args.max_chunks == 200:
            raise RuntimeError("full analysis unexpectedly ended before 30 ns")
        print(json.dumps({
            "run_id": run_id,
            "mode": "SMOKE_TEST",
            "chunks": args.max_chunks,
            "frames": frame_index,
            "finite_metrics": all(
                np.isfinite(float(value))
                for item in frame_rows
                for key, value in item.items()
                if key.endswith("_A")
            ),
            "F430_mapped": len(groups["f430"]) == 2,
            "ligand_heavy_atoms": len(groups["ligand_heavy"]),
            "backbone_atoms": len(groups["backbone"]),
        }, sort_keys=True))
        return 0
    if aligned_writer is not None:
        os.replace(str(aligned_path) + ".tmp", aligned_path)

    times = np.asarray([float(item["time_ns"]) for item in frame_rows])
    summary_windows = {}
    for label, (start, end) in WINDOWS_NS.items():
        mask = (times >= start) & (times <= end)
        selected = [frame_rows[index] for index in np.flatnonzero(mask)]
        summary_windows[label] = {
            "n_frames": len(selected),
            "ligand_RMSD_median_A": float(np.median([item["ligand_heavy_RMSD_site1_F430_aligned_A"] for item in selected])),
            "target_O_Ni_median_A": float(np.median([item["registered_target_O_to_site1_Ni_A"] for item in selected])),
            "pre_reactive_occupancy": float(np.mean([item["pre_reactive_O_Ni_le_4A"] for item in selected])),
            **{f"pose_retained_occupancy_{threshold}": float(np.mean([item[f"pose_retained_{threshold}"] for item in selected])) for threshold in POSE_THRESHOLDS},
        }
    primary_mask = (times >= 20.0) & (times <= 200.0)
    all_retained = np.asarray([bool(item["pose_retained_primary_4A_5A"]) for item in frame_rows])
    primary_retained = all_retained[primary_mask]
    event_time_all, longest_loss_all = longest_false_event(times, all_retained)
    event_time_primary, longest_loss_primary = longest_false_event(
        times[primary_mask], primary_retained
    )
    ni_columns = [f"{site}_Ni_{nitrogen}_A" for site in ("site1_H700", "site2_I800") for nitrogen in NI_N_NAMES]
    f430_joint = np.asarray([bool(item["dual_F430_Ni_N_joint_integrity"]) for item in frame_rows])
    summary = {
        "schema_version": "formal-DCD-whole-unwrapped-aligned-200ns-v01",
        "run_id": run_id,
        "run_index": args.run_index,
        "receptor_id": manifest_row["receptor_id"],
        "display_label": manifest_row["display_label"],
        "pose_id": manifest_row["pose_id"],
        "replicate": int(manifest_row["replicate"]),
        "analysis_status": "PASS",
        "timestamp_utc": utc_now(),
        "analysis_script_sha256": sha256(Path(__file__).resolve()),
        "protocol_sha256": sha256(args.protocol),
        "manifest_sha256": sha256(args.manifest),
        "homology_map_sha256": sha256(args.homology_map),
        "topology_sha256": sha256(topology_path),
        "reference_state_sha256": sha256(state_path),
        "dcd_chunk_count": len(dcds),
        "source_DCD_chunk_hash_verification_pass": True,
        "frame_count": frame_index,
        "time_end_ns": float(times[-1]),
        "transformations": ["make_molecules_whole", "continuous_molecule_unwrap", "reference_complex_assembly", "protein_backbone_Kabsch_alignment", "site1_F430_local_ligand_alignment"],
        "windows": summary_windows,
        "initialized_pose_loss_event_time_ns_all_production": event_time_all,
        "initialized_pose_loss_event_observed_all_production": event_time_all is not None,
        "longest_continuous_pose_loss_ns_all_production": longest_loss_all,
        "initialized_pose_loss_event_time_ns_primary_after_20ns": event_time_primary,
        "initialized_pose_loss_event_observed_primary_after_20ns": event_time_primary is not None,
        "longest_continuous_pose_loss_ns_primary_after_20ns": longest_loss_primary,
        "F430_QA": {
            "joint_integrity_occupancy_all_frames": float(np.mean(f430_joint)),
            "joint_integrity_occupancy_primary_20_200ns": float(np.mean(f430_joint[primary_mask])),
            "trajectory_gate_pass": float(np.mean(f430_joint)) >= 0.99,
            "minimum_Ni_N_A": float(min(min(float(item[column]) for column in ni_columns) for item in frame_rows)),
            "maximum_Ni_N_A": float(max(max(float(item[column]) for column in ni_columns) for item in frame_rows)),
            "per_bond_occupancy_1p75_2p35": {column: float(np.mean([1.75 <= float(item[column]) <= 2.35 for item in frame_rows])) for column in ni_columns},
        },
    }
    contact_rows = []
    for index, ((chain, resid, resname), homolog_label) in enumerate(residue_meta):
        contact_row = {
            "run_id": run_id,
            "receptor_id": manifest_row["receptor_id"],
            "pose_id": manifest_row["pose_id"],
            "replicate": int(manifest_row["replicate"]),
            "chain": chain,
            "resid": resid,
            "resname": resname,
            "homology_label": homolog_label,
        }
        for label in CONTACT_WINDOWS_NS:
            if window_frame_counts[label] <= 0:
                raise RuntimeError(f"{run_id}: no contact frames in {label}")
            contact_row[f"contact_occupancy_4A_{label}"] = float(
                contact_counts[label][4.0][index] / window_frame_counts[label]
            )
            contact_row[f"contact_occupancy_5A_{label}"] = float(
                contact_counts[label][5.0][index] / window_frame_counts[label]
            )
        contact_row["primary_contact_4A"] = bool(
            contact_counts["primary_20_200ns"][4.0][index] > 0
        )
        contact_rows.append(contact_row)
    output_dir.mkdir(parents=True, exist_ok=True)
    atomic_tsv(output_dir / "frame_metrics_50ps_200ns_v01.tsv", frame_rows)
    atomic_tsv(output_dir / "residue_contact_occupancy_200ns_v01.tsv", contact_rows)
    provenance_path = output_dir / "source_DCD_provenance_200ns_v01.tsv"
    atomic_tsv(provenance_path, source_dcd_rows)
    summary_path = output_dir / "trajectory_summary_200ns_v01.json"
    atomic_json(summary_path, summary)
    artifacts = [
        output_dir / "frame_metrics_50ps_200ns_v01.tsv",
        output_dir / "residue_contact_occupancy_200ns_v01.tsv",
        provenance_path,
        summary_path,
    ]
    if args.write_aligned_dcd:
        artifacts.append(aligned_path)
    atomic_json(output_dir / "analysis_complete_200ns_v01.json", {
        "run_id": run_id,
        "status": "FORMAL_DCD_200NS_ANALYSIS_COMPLETE",
        "F430_QA_pass": summary["F430_QA"]["trajectory_gate_pass"],
        "analysis_script_sha256": summary["analysis_script_sha256"],
        "protocol_sha256": summary["protocol_sha256"],
        "manifest_sha256": summary["manifest_sha256"],
        "homology_map_sha256": summary["homology_map_sha256"],
        "source_DCD_chunk_hash_verification_pass": True,
        "artifact_sha256": {path.name: sha256(path) for path in artifacts},
        "timestamp_utc": utc_now(),
    })
    print(json.dumps({"run_id": run_id, "frames": frame_index, "F430_QA": summary["F430_QA"]["trajectory_gate_pass"], "pose_loss_event_ns": event_time_all}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
