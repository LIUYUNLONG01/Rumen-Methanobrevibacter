#!/usr/bin/env python3
"""Run the registered no-fee GAFF2/QM dual-pose formal MCR/3-NOP program.

Production is fail-closed.  QA dry builds and the final-forcefield benchmark may
run after parameter authorization, but trajectory integration requires the full
machine-readable preflight decision to be GO.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import openmm
from openmm import Vec3, XmlSerializer, unit
from openmm.app import (
    DCDReporter,
    ForceField,
    HBonds,
    Modeller,
    PDBFile,
    PME,
    Simulation,
    forcefield as openmm_forcefield,
)

# Reuse the cofactor/topology and geometry code that passed the 12-system setup
# qualification.  No Amber/OpenFF parameters from that workflow enter the formal
# ForceField below.
from run_dual_f430_pose_family_qualification_v01 import (
    HYDROGEN_XML,
    POSES,
    SOLVENT_NAMES,
    add_restraints,
    build_atom_groups,
    copy_dual_f430_receptor,
    geometry_metrics,
    identify_f430_sites,
    prepare_ligand,
    select_platform,
    set_restraints,
)
from gaff2_charmm_bridge_runtime_v01 import patch_ligand_coulomb14


ROOT = Path(__file__).resolve().parents[1]
MD = ROOT / "06_MD_refinement"
WORK = MD / "dual_F430_pose_family_qualification_v01"
PARAM = MD / "parameters/free_route_v01"
QA = MD / "QA"

DEFAULT_MANIFEST = MD / "source_data/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv"
SOURCE_MANIFEST = WORK / "source_manifest_v01.tsv"
PARAMETER_REPORT = PARAM / "3NOP_GAFF220_QMlinkfit_formal_parameter_readiness_v01.json"
PARAMETER_CERTIFICATE = PARAM / "3NOP_GAFF220_QMlinkfit_formal_parameter_certificate_v01.json"
LIGAND_XML = PARAM / "gaff2_charmm_bridge_v01/3NOP_GAFF220_AM1BCC_QMlinkfit_CHARMM_bridge_v01.xml"
BASE_GAFF_XML = PARAM / "gaff2_am1bcc/3NOP_GAFF220_AM1BCC_ligand_system_v01.xml"
CHARMM36_2024_XML = (
    Path(openmm_forcefield.__file__).resolve().parent / "data/charmm36_2024.xml"
)
CHARMM36_2024_WATER_XML = (
    Path(openmm_forcefield.__file__).resolve().parent
    / "data/charmm36_2024/water.xml"
)
F430_QA = QA / "F430_bundled_forcefield_QA_v01.tsv"
LIGAND_QA = QA / "3NOP_GAFF220_QMlinkfit_formal_parameter_certificate_QA_v01.tsv"
QMFIT_QA = QA / "3NOP_GAFF220_QMlinkfit_QA_v01.tsv"
BRIDGE_QA = QA / "3NOP_GAFF220_QMlinkfit_CHARMM_bridge_QA_v01.tsv"
DRY_COMPLEX_QA = QA / "3NOP_GAFF220_QMlinkfit_representative_dry_complex_QA_v01.tsv"
SOLVATED_SHORT_QA = QA / "3NOP_GAFF220_QMlinkfit_solvated_short_MD_QA_v01.tsv"
PREFLIGHT = MD / "dual_F430_pose_family_formal_production_GAFF2_QMfit_preflight_v02.json"
RUNTIME_LOCK = PARAM / "dual_pose_formal_runtime_lock_GAFF2_QMfit_v02.json"
DRY_BUILD_QA = QA / "MD_dual_pose_formal_GAFF2_QMfit_dry_build_QA_v02.tsv"
BENCHMARK_JSON = MD / "server/dual_pose_formal_GAFF2_QMfit_gpu_benchmark_v02.json"

DEFAULT_PRODUCTION_ROOT = MD / "formal_production_GAFF2_QMfit_v02/results"
DEFAULT_DRY_BUILD_ROOT = MD / "formal_dry_build_GAFF2_QMfit_v02/results"

EVIDENCE_PRODUCTION = "FORMAL_DUAL_F430_GAFF2_QMFIT_PRODUCTION"
EVIDENCE_DRY_BUILD = "FORMAL_GAFF2_QMFIT_DRY_BUILD_QA_NOT_PRODUCTION"
EVIDENCE_BENCHMARK = "FORMAL_GAFF2_QMFIT_GPU_BENCHMARK"

FORCEFIELD_POLICY = (
    "CHARMM36m Jul-2024 protein/F430 + CHARMM TIP3P/ions + GAFF 2.2.20 3-NOP "
    "with frozen AmberTools 24.8 AM1-BCC charges and preregistered relaxed-QM "
    "C1-C4-O5-N6 torsion correction"
)

BUILD = {
    "temperature_K": 310.0,
    "pressure_atm": 1.0,
    "ionic_strength_M": 0.15,
    "box_padding_nm_each_side": 1.0,
    "nonbonded_cutoff_nm": 1.0,
    "ewald_error_tolerance": 5e-4,
    "equilibration_timestep_fs": 1.0,
    "production_timestep_fs": 2.0,
    "minimize_iterations": 5000,
    "heating_temperatures_K": [50, 100, 150, 200, 250, 310],
    "heating_ps_each": 10.0,
    "release_schedule_kJ_mol_nm2": [250.0, 100.0, 25.0, 0.0],
    "release_ps_each": 25.0,
    "barostat_frequency_steps": 25,
}

INTEGRITY = {
    "Ni_N_min_A": 1.75,
    "Ni_N_max_A": 2.35,
    "severe_overlap_min_A": 1.20,
}


class GateBlocked(RuntimeError):
    """A registered scientific or machine gate is not open."""


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def openmm_seed(seed: int) -> int:
    """Map registered audit seeds to OpenMM's positive signed-32-bit domain."""
    return int(seed % 2147483646) + 1


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)


def atomic_write_json(path: Path, payload: dict[str, object]) -> None:
    atomic_write_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def atomic_write_gzip_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with gzip.open(temporary, "wt", encoding="utf-8") as handle:
        handle.write(text)
    os.replace(temporary, path)


def atomic_write_pdb_gz(path: Path, topology, positions) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with gzip.open(temporary, "wt", encoding="ascii") as handle:
        PDBFile.writeFile(topology, positions, handle, keepIds=False)
    os.replace(temporary, path)


def atomic_write_solute_pdb_gz(path: Path, topology, positions) -> None:
    modeller = Modeller(topology, positions)
    modeller.delete(
        [residue for residue in modeller.topology.residues() if residue.name in SOLVENT_NAMES]
    )
    atomic_write_pdb_gz(path, modeller.topology, modeller.positions)


def atomic_checkpoint(simulation: Simulation, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    simulation.saveCheckpoint(str(temporary))
    os.replace(temporary, path)


def write_tsv_atomic(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty TSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def all_qa_pass(path: Path) -> bool:
    if not path.exists():
        return False
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return bool(rows) and all(row.get("status") == "PASS" for row in rows)


def load_json(path: Path) -> dict[str, object]:
    if not path.exists():
        raise GateBlocked(f"missing required file: {path}")
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise GateBlocked(f"invalid JSON in {path}: {exc}") from exc


def require_parameter_authorization() -> dict[str, object]:
    report = load_json(PARAMETER_REPORT)
    if report.get("authorization") != "AUTHORIZED_FORMAL_BUILD_QA":
        raise GateBlocked(
            "3-NOP GAFF2/QM parameter route is not AUTHORIZED_FORMAL_BUILD_QA"
        )
    certificate = load_json(PARAMETER_CERTIFICATE)
    if certificate.get("authorization") != "AUTHORIZED_FORMAL_BUILD_QA":
        raise GateBlocked("3-NOP GAFF2/QM parameter certificate is not authorized")
    if report.get("forcefield_policy") != FORCEFIELD_POLICY:
        raise GateBlocked("parameter readiness force-field policy differs from runner")
    if certificate.get("forcefield_policy") != FORCEFIELD_POLICY:
        raise GateBlocked("parameter certificate force-field policy differs from runner")
    required = [
        PARAMETER_CERTIFICATE,
        LIGAND_XML,
        BASE_GAFF_XML,
        CHARMM36_2024_XML,
        CHARMM36_2024_WATER_XML,
    ]
    missing = [str(path) for path in required if not path.exists() or path.stat().st_size == 0]
    if missing:
        raise GateBlocked("authorized parameter artifacts are missing: " + ", ".join(missing))
    if report.get("certificate_file_sha256") != sha256(PARAMETER_CERTIFICATE):
        raise GateBlocked("parameter certificate file hash differs from readiness record")
    if not all_qa_pass(F430_QA):
        raise GateBlocked(f"bundled CHARMM36m F430 QA is absent or failed: {F430_QA}")
    for path in (LIGAND_QA, QMFIT_QA, BRIDGE_QA, DRY_COMPLEX_QA, SOLVATED_SHORT_QA):
        if not all_qa_pass(path):
            raise GateBlocked(f"3-NOP GAFF2/QM prerequisite QA is absent or failed: {path}")
    return report


def require_full_production_preflight() -> dict[str, object]:
    preflight = load_json(PREFLIGHT)
    if preflight.get("decision") != "GO":
        raise GateBlocked(
            f"formal production preflight is {preflight.get('decision')!r}, expected 'GO'"
        )
    return preflight


def require_candidate_runtime() -> dict[str, object]:
    lock = load_json(RUNTIME_LOCK)
    if lock.get("authorization") not in {
        "CANDIDATE_PENDING_FORMAL_FORCEFIELD_QA",
        "LOCKED_FOR_FORMAL_PRODUCTION",
    }:
        raise GateBlocked("formal runtime lock is neither a candidate nor production-locked")
    return lock


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise GateBlocked(f"formal manifest is missing: {path}")
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 36 or len({row["run_id"] for row in rows}) != 36:
        raise GateBlocked("formal manifest must contain 36 unique runs")
    return rows


def select_run(path: Path, run_id: str) -> dict[str, str]:
    matches = [row for row in read_manifest(path) if row["run_id"] == run_id]
    if len(matches) != 1:
        raise GateBlocked(f"run_id must resolve exactly once: {run_id}")
    row = matches[0]
    if row["forcefield_policy"] != FORCEFIELD_POLICY:
        raise GateBlocked("manifest force-field policy differs from the frozen runner policy")
    expected_parameter_hashes = {
        "parameter_certificate_sha256": sha256(PARAMETER_CERTIFICATE),
        "ligand_bridge_sha256": sha256(LIGAND_XML),
        "standalone_GAFF2_system_sha256": sha256(BASE_GAFF_XML),
    }
    for field, expected in expected_parameter_hashes.items():
        if row.get(field) != expected:
            raise GateBlocked(f"manifest {field} differs from the frozen parameter artifact")
    if row.get("parameter_route") != "GAFF220_AM1BCC_RELAXED_QM_LINKFIT_V01":
        raise GateBlocked("manifest parameter route differs from the audited no-fee route")
    if row["analysis_inclusion"] != "INCLUDE_ALL_PREREGISTERED_RUNS":
        raise GateBlocked("manifest contains a selective analysis-inclusion policy")
    if row["formal_rebuild_policy"] != "FRESH_REBUILD_FROM_REGISTERED_SOLUTE_NOT_QUALIFICATION_ENDPOINT":
        raise GateBlocked("manifest does not require a fresh formal rebuild")
    return row


def source_paths(row: dict[str, str]) -> tuple[Path, Path]:
    receptor = WORK / "inputs/receptors" / (
        f"{row['receptor_id']}_MCR_relaxed_aligned_with_2F430_v01.pdb"
    )
    ligand = Path(POSES[row["pose_id"]]["path"])
    if not receptor.exists() or not ligand.exists():
        raise GateBlocked(f"registered receptor or pose source is missing for {row['run_id']}")
    observed = (sha256(receptor), sha256(ligand))
    expected = (row["receptor_sha256"], row["registered_pose_sha256"])
    if observed != expected:
        raise GateBlocked(
            f"registered source hash mismatch for {row['run_id']}: {observed} != {expected}"
        )
    return receptor, ligand


def rigid_flip(positions_nm: np.ndarray, seed: int, replicate: int) -> tuple[np.ndarray, int]:
    centered = positions_nm - positions_nm.mean(axis=0)
    _, _, axes = np.linalg.svd(centered, full_matrices=False)
    aligned = centered @ axes.T
    flips = np.asarray(
        [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float
    )
    index = (seed + replicate) % len(flips)
    return aligned * flips[index], int(index)


def force_summary(system) -> dict[str, int]:
    summary: dict[str, int] = {}
    for force in system.getForces():
        name = type(force).__name__
        summary[name] = summary.get(name, 0) + 1
    return summary


def total_charge_e(system) -> float:
    nonbonded = next(
        force for force in system.getForces() if isinstance(force, openmm.NonbondedForce)
    )
    return float(
        sum(
            nonbonded.getParticleParameters(index)[0].value_in_unit(unit.elementary_charge)
            for index in range(nonbonded.getNumParticles())
        )
    )


def finite_potential(simulation: Simulation) -> float:
    value = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole
    )
    if not math.isfinite(value):
        raise RuntimeError(f"non-finite potential energy: {value}")
    return float(value)


def build_formal_system(row: dict[str, str]) -> dict[str, object]:
    receptor_path, ligand_path = source_paths(row)
    receptor_topology, receptor_positions = copy_dual_f430_receptor(receptor_path)

    Modeller.loadHydrogenDefinitions(str(HYDROGEN_XML))
    forcefield = ForceField(
        "charmm36_2024.xml",
        "charmm36_2024/water.xml",
        str(LIGAND_XML),
    )
    modeller = Modeller(receptor_topology, receptor_positions)
    modeller.addHydrogens(forcefield, pH=7.4)

    _, ligand = prepare_ligand(row["pose_id"], assign_charges=False)
    modeller.add(ligand.to_topology().to_openmm(), ligand.conformers[0].to_openmm())

    dry_positions = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    transformed, flip_index = rigid_flip(
        dry_positions, int(row["solvation_seed"]), int(row["replicate"])
    )
    dry_extent = transformed.max(axis=0) - transformed.min(axis=0)
    box_lengths = dry_extent + 2.0 * BUILD["box_padding_nm_each_side"]
    modeller = Modeller(modeller.topology, unit.Quantity(transformed, unit.nanometer))

    random.seed(int(row["solvation_seed"]))
    np.random.seed(int(row["solvation_seed"]) % (2**32 - 1))
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        boxSize=Vec3(*box_lengths) * unit.nanometer,
        ionicStrength=BUILD["ionic_strength_M"] * unit.molar,
        neutralize=True,
    )

    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=BUILD["nonbonded_cutoff_nm"] * unit.nanometer,
        constraints=HBonds,
        rigidWater=True,
        ewaldErrorTolerance=BUILD["ewald_error_tolerance"],
    )
    ligand_patch = patch_ligand_coulomb14(
        system, modeller.topology, BASE_GAFF_XML
    )
    if (
        ligand_patch["reference_exception_count"] != 63
        or ligand_patch["patched_exception_count"] != 63
        or ligand_patch["max_ligand_particle_charge_delta_e"] > 1e-8
    ):
        raise RuntimeError(f"GAFF2 Coulomb 1-4 runtime mapping failed: {ligand_patch}")

    f430_sites = identify_f430_sites(modeller.topology)
    for site_label, residue in f430_sites.items():
        atoms = list(residue.atoms())
        if len(atoms) != 108:
            raise RuntimeError(f"{site_label} has {len(atoms)} atoms, expected 108")

    barostat = openmm.MonteCarloBarostat(
        BUILD["pressure_atm"] * unit.atmosphere,
        BUILD["temperature_K"] * unit.kelvin,
        0,
    )
    barostat.setRandomNumberSeed(openmm_seed(int(row["barostat_seed"])))
    system.addForce(barostat)

    positions_nm = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    groups = build_atom_groups(modeller.topology)
    restraint_counts = add_restraints(system, modeller.topology, positions_nm)
    initial_metrics = geometry_metrics(
        groups, positions_nm, positions_nm, row["pose_id"]
    )
    residues = list(modeller.topology.residues())
    atom_count = sum(1 for _ in modeller.topology.atoms())
    metadata = {
        "run_id": row["run_id"],
        "receptor_id": row["receptor_id"],
        "pose_id": row["pose_id"],
        "replicate": int(row["replicate"]),
        "forcefield_policy": FORCEFIELD_POLICY,
        "protein_source": str(receptor_path),
        "protein_sha256": sha256(receptor_path),
        "ligand_source": str(ligand_path),
        "ligand_sha256": sha256(ligand_path),
        "parameter_certificate_sha256": sha256(PARAMETER_CERTIFICATE),
        "ligand_ffxml_sha256": sha256(LIGAND_XML),
        "standalone_GAFF2_system_sha256": sha256(BASE_GAFF_XML),
        "charmm36_2024_sha256": sha256(CHARMM36_2024_XML),
        "charmm36_2024_water_sha256": sha256(CHARMM36_2024_WATER_XML),
        "GAFF2_Coulomb14_patch": ligand_patch,
        "solvation_seed": int(row["solvation_seed"]),
        "velocity_seed": int(row["velocity_seed"]),
        "barostat_seed": int(row["barostat_seed"]),
        "effective_openmm_velocity_seed": openmm_seed(int(row["velocity_seed"])),
        "effective_openmm_barostat_seed": openmm_seed(int(row["barostat_seed"])),
        "rigid_flip_index": flip_index,
        "dry_extent_nm": [float(value) for value in dry_extent],
        "box_lengths_nm": [float(value) for value in box_lengths],
        "total_atoms": atom_count,
        "water_residues": sum(r.name in {"HOH", "WAT", "TIP3"} for r in residues),
        "ion_residues": sum(r.name in {"NA", "CL", "Na+", "Cl-"} for r in residues),
        "net_charge_e": total_charge_e(system),
        "F430_residue_count": len(f430_sites),
        "F430_atoms_each": {
            key: len(list(residue.atoms())) for key, residue in f430_sites.items()
        },
        "F430_parameter_source": "OpenMM charmm36_2024.xml; audited against the published Ni(I)-F430 source",
        "restraint_particle_counts": restraint_counts,
        "force_summary": force_summary(system),
        "initial_geometry": initial_metrics,
        "openmm_version": openmm.version.full_version,
        "timestamp_utc": utc_now(),
    }
    if system.getNumParticles() != atom_count:
        raise RuntimeError(
            f"system/topology particle mismatch: {system.getNumParticles()} != {atom_count}"
        )
    return {
        "modeller": modeller,
        "system": system,
        "groups": groups,
        "barostat": barostat,
        "metadata": metadata,
    }


def make_simulation(
    topology,
    system,
    *,
    temperature_K: float,
    timestep_fs: float,
    seed: int,
    platform_name: str,
    threads: int,
    device_index: str,
    precision: str,
) -> tuple[Simulation, openmm.LangevinMiddleIntegrator, dict[str, str]]:
    integrator = openmm.LangevinMiddleIntegrator(
        temperature_K * unit.kelvin,
        1.0 / unit.picosecond,
        timestep_fs * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(openmm_seed(seed))
    platform, properties = select_platform(
        platform_name, threads, device_index, precision
    )
    simulation = Simulation(topology, system, integrator, platform, properties)
    observed_properties: dict[str, str] = {}
    for name in platform.getPropertyNames():
        try:
            observed_properties[name] = platform.getPropertyValue(simulation.context, name)
        except Exception:
            continue
    return simulation, integrator, observed_properties


def integrity_checks(metrics: dict[str, float]) -> dict[str, bool]:
    ni_n = all(
        INTEGRITY["Ni_N_min_A"] <= metrics[f"{site}_Ni_{nitrogen}_A"] <= INTEGRITY["Ni_N_max_A"]
        for site in ("site1_H700", "site2_I800")
        for nitrogen in ("N1", "N2", "N3", "N6")
    )
    overlap = all(
        metrics[f"{site}_protein_F430_heavy_min_A"] >= INTEGRITY["severe_overlap_min_A"]
        for site in ("site1_H700", "site2_I800")
    ) and metrics["ligand_protein_heavy_min_A"] >= INTEGRITY["severe_overlap_min_A"]
    return {"dual_F430_Ni_N": ni_n, "no_severe_overlap": overlap}


def run_dry_build(row: dict[str, str], args: argparse.Namespace) -> Path:
    payload = build_formal_system(row)
    modeller = payload["modeller"]
    system = payload["system"]
    groups = payload["groups"]
    metadata = payload["metadata"]
    simulation, _, properties = make_simulation(
        modeller.topology,
        system,
        temperature_K=50.0,
        timestep_fs=BUILD["equilibration_timestep_fs"],
        seed=int(row["velocity_seed"]),
        platform_name=args.platform,
        threads=args.threads,
        device_index=args.device_index,
        precision=args.precision,
    )
    simulation.context.setPositions(modeller.positions)
    energy_initial = finite_potential(simulation)
    simulation.minimizeEnergy(
        tolerance=200.0 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=args.dry_minimize_iterations,
    )
    simulation.context.setVelocitiesToTemperature(
        50.0 * unit.kelvin, openmm_seed(int(row["velocity_seed"]))
    )
    if args.dry_steps:
        simulation.step(args.dry_steps)
    state = simulation.context.getState(getPositions=True, getEnergy=True, getForces=True)
    positions_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    coordinates_finite = bool(np.isfinite(positions_nm).all())
    if not coordinates_finite:
        raise RuntimeError("dry-build minimization produced non-finite coordinates")
    reference_nm = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    metrics = geometry_metrics(groups, reference_nm, positions_nm, row["pose_id"])
    checks = integrity_checks(metrics)
    checks.update(
        {
            "finite_initial_energy": math.isfinite(energy_initial),
            "finite_final_energy": math.isfinite(
                state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            ),
            "finite_coordinates": coordinates_finite,
            "neutralized_system": abs(float(metadata["net_charge_e"])) < 1e-4,
            "dual_F430_count": metadata["F430_residue_count"] == 2,
            "dual_F430_atoms": set(metadata["F430_atoms_each"].values()) == {108},
            "topology_system_particles": system.getNumParticles() == metadata["total_atoms"],
        }
    )
    cell_id = f"{row['receptor_id']}_{row['pose_id']}"
    output = args.output_root / f"{cell_id}_dry_build_v01.json"
    result = {
        **metadata,
        "cell_id": cell_id,
        "source_run_id": row["run_id"],
        "evidence_class": EVIDENCE_DRY_BUILD,
        "formal_production_frames": 0,
        "dry_minimize_iterations": args.dry_minimize_iterations,
        "dry_integration_steps": args.dry_steps,
        "platform": simulation.context.getPlatform().getName(),
        "platform_properties": properties,
        "initial_potential_energy_kJ_mol": energy_initial,
        "final_potential_energy_kJ_mol": state.getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        ),
        "final_geometry": metrics,
        "checks": checks,
        "QA_pass": all(checks.values()),
    }
    atomic_write_json(output, result)
    print(output)
    return output


def equilibration_trace_row(
    simulation: Simulation,
    groups: dict[str, object],
    reference_nm: np.ndarray,
    pose_id: str,
    stage: str,
) -> dict[str, object]:
    state = simulation.context.getState(getPositions=True, getEnergy=True)
    positions_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    return {
        "stage": stage,
        "step": simulation.currentStep,
        "time_ps": state.getTime().value_in_unit(unit.picosecond),
        "potential_energy_kJ_mol": state.getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        ),
        **geometry_metrics(groups, reference_nm, positions_nm, pose_id),
    }


def equilibrate(
    simulation: Simulation,
    integrator: openmm.LangevinMiddleIntegrator,
    barostat: openmm.MonteCarloBarostat,
    groups: dict[str, object],
    reference_nm: np.ndarray,
    row: dict[str, str],
) -> list[dict[str, object]]:
    trace = [
        equilibration_trace_row(
            simulation, groups, reference_nm, row["pose_id"], "initial"
        )
    ]
    simulation.minimizeEnergy(
        tolerance=50.0 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=BUILD["minimize_iterations"],
    )
    trace.append(
        equilibration_trace_row(
            simulation, groups, reference_nm, row["pose_id"], "minimized"
        )
    )

    set_restraints(
        simulation, all_solute=0.0, backbone=1000.0, f430_core=1000.0, ligand=1000.0
    )
    simulation.context.setVelocitiesToTemperature(
        50.0 * unit.kelvin, openmm_seed(int(row["velocity_seed"]))
    )
    steps_per_ps = int(round(1000.0 / BUILD["equilibration_timestep_fs"]))
    for temperature in BUILD["heating_temperatures_K"]:
        integrator.setTemperature(float(temperature) * unit.kelvin)
        simulation.step(int(BUILD["heating_ps_each"] * steps_per_ps))
        trace.append(
            equilibration_trace_row(
                simulation,
                groups,
                reference_nm,
                row["pose_id"],
                f"NVT_{temperature}K",
            )
        )

    barostat.setFrequency(BUILD["barostat_frequency_steps"])
    simulation.context.reinitialize(preserveState=True)
    for force_constant in BUILD["release_schedule_kJ_mol_nm2"]:
        set_restraints(
            simulation,
            all_solute=0.0,
            backbone=force_constant,
            f430_core=force_constant,
            ligand=force_constant,
        )
        simulation.step(int(BUILD["release_ps_each"] * steps_per_ps))
        trace.append(
            equilibration_trace_row(
                simulation,
                groups,
                reference_nm,
                row["pose_id"],
                f"NPT_release_k{force_constant:g}",
            )
        )
    integrator.setStepSize(BUILD["production_timestep_fs"] * unit.femtosecond)
    simulation.currentStep = 0
    simulation.context.setTime(0.0 * unit.picosecond)
    return trace


def build_and_equilibrate_production(
    row: dict[str, str], args: argparse.Namespace, run_dir: Path
) -> tuple[Simulation, dict[str, object], np.ndarray]:
    build_dir = run_dir / "build"
    complete_path = build_dir / "build_complete_v01.json"
    if complete_path.exists():
        return load_equilibrated_build(row, args, run_dir)

    payload = build_formal_system(row)
    modeller = payload["modeller"]
    system = payload["system"]
    groups = payload["groups"]
    metadata = payload["metadata"]
    barostat = payload["barostat"]
    simulation, integrator, properties = make_simulation(
        modeller.topology,
        system,
        temperature_K=50.0,
        timestep_fs=BUILD["equilibration_timestep_fs"],
        seed=int(row["velocity_seed"]),
        platform_name=args.platform,
        threads=args.threads,
        device_index=args.device_index,
        precision=args.precision,
    )
    simulation.context.setPositions(modeller.positions)
    reference_nm = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    trace = equilibrate(
        simulation, integrator, barostat, groups, reference_nm, row
    )
    state = simulation.context.getState(
        getPositions=True,
        getVelocities=True,
        getEnergy=True,
        getParameters=True,
        enforcePeriodicBox=False,
    )
    final_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    final_metrics = geometry_metrics(groups, reference_nm, final_nm, row["pose_id"])
    checks = integrity_checks(final_metrics)
    checks["finite_energy"] = math.isfinite(
        state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    if not all(checks.values()):
        raise RuntimeError(f"equilibrated build failed integrity checks: {checks}")

    build_dir.mkdir(parents=True, exist_ok=True)
    system_path = build_dir / "formal_system_v01.xml.gz"
    topology_path = build_dir / "formal_solvated_topology_v01.pdb.gz"
    solute_topology_path = build_dir / "formal_solute_topology_v01.pdb.gz"
    reference_path = build_dir / "formal_analysis_reference_state_v01.xml.gz"
    checkpoint_path = build_dir / "equilibrated_checkpoint_v01.chk"
    trace_path = build_dir / "equilibration_trace_v01.tsv"
    metadata_path = build_dir / "build_metadata_v01.json"
    atomic_write_gzip_text(system_path, XmlSerializer.serialize(system))
    atomic_write_pdb_gz(topology_path, modeller.topology, state.getPositions())
    atomic_write_solute_pdb_gz(
        solute_topology_path, modeller.topology, state.getPositions()
    )
    atomic_write_gzip_text(reference_path, XmlSerializer.serialize(state))
    atomic_checkpoint(simulation, checkpoint_path)
    write_tsv_atomic(trace_path, trace)
    metadata.update(
        {
            "evidence_class": EVIDENCE_PRODUCTION,
            "production_ns": 0,
            "platform": simulation.context.getPlatform().getName(),
            "platform_properties": properties,
            "equilibrated_geometry": final_metrics,
            "equilibration_checks": checks,
        }
    )
    atomic_write_json(metadata_path, metadata)
    artifacts = [
        system_path,
        topology_path,
        solute_topology_path,
        reference_path,
        checkpoint_path,
        trace_path,
        metadata_path,
    ]
    atomic_write_json(
        complete_path,
        {
            "run_id": row["run_id"],
            "status": "BUILD_AND_EQUILIBRATION_COMPLETE",
            "production_ns": 0,
            "timestamp_utc": utc_now(),
            "artifact_sha256": {path.name: sha256(path) for path in artifacts},
        },
    )
    return simulation, groups, final_nm


def verify_build_artifacts(run_dir: Path) -> dict[str, object]:
    build_dir = run_dir / "build"
    complete = load_json(build_dir / "build_complete_v01.json")
    for name, expected in complete.get("artifact_sha256", {}).items():
        path = build_dir / name
        if not path.exists() or sha256(path) != expected:
            raise GateBlocked(f"equilibrated build artifact hash mismatch: {path}")
    return complete


def load_equilibrated_build(
    row: dict[str, str], args: argparse.Namespace, run_dir: Path
) -> tuple[Simulation, dict[str, object], np.ndarray]:
    verify_build_artifacts(run_dir)
    build_dir = run_dir / "build"
    with gzip.open(build_dir / "formal_system_v01.xml.gz", "rt", encoding="utf-8") as handle:
        system = XmlSerializer.deserialize(handle.read())
    with gzip.open(build_dir / "formal_solvated_topology_v01.pdb.gz", "rt", encoding="ascii") as handle:
        pdb = PDBFile(handle)
    with gzip.open(
        build_dir / "formal_analysis_reference_state_v01.xml.gz", "rt", encoding="utf-8"
    ) as handle:
        reference_state = XmlSerializer.deserialize(handle.read())
    reference_nm = reference_state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    simulation, _, _ = make_simulation(
        pdb.topology,
        system,
        temperature_K=BUILD["temperature_K"],
        timestep_fs=BUILD["production_timestep_fs"],
        seed=int(row["velocity_seed"]),
        platform_name=args.platform,
        threads=args.threads,
        device_index=args.device_index,
        precision=args.precision,
    )
    simulation.loadCheckpoint(str(build_dir / "equilibrated_checkpoint_v01.chk"))
    groups = build_atom_groups(pdb.topology)
    return simulation, groups, np.asarray(reference_nm)


def complete_chunks(run_dir: Path) -> list[tuple[int, Path, dict[str, object]]]:
    completed = []
    for path in sorted((run_dir / "chunks").glob("chunk_*/chunk_complete_v01.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        index = int(payload["chunk_index"])
        chunk_dir = path.parent
        hashes = payload.get("artifact_sha256", {})
        if not hashes or any(
            not (chunk_dir / name).exists() or sha256(chunk_dir / name) != digest
            for name, digest in hashes.items()
        ):
            raise GateBlocked(f"completed chunk artifact hash mismatch: {chunk_dir}")
        completed.append((index, chunk_dir, payload))
    observed = [index for index, _, _ in completed]
    if observed != list(range(1, len(observed) + 1)):
        raise GateBlocked(f"non-contiguous completed chunks: {observed}")
    return completed


def resume_checkpoint(
    simulation: Simulation, run_dir: Path, completed: list[tuple[int, Path, dict[str, object]]]
) -> int:
    if completed:
        index, chunk_dir, _ = completed[-1]
        simulation.loadCheckpoint(str(chunk_dir / "end_checkpoint_v01.chk"))
        simulation.currentStep = index * 500000
        return index
    simulation.loadCheckpoint(str(run_dir / "build/equilibrated_checkpoint_v01.chk"))
    simulation.currentStep = 0
    return 0


def solute_atom_indices(topology) -> list[int]:
    return [
        atom.index for atom in topology.atoms() if atom.residue.name not in SOLVENT_NAMES
    ]


def run_one_chunk(
    simulation: Simulation,
    groups: dict[str, object],
    reference_nm: np.ndarray,
    row: dict[str, str],
    run_dir: Path,
    chunk_index: int,
) -> dict[str, object]:
    timestep_fs = BUILD["production_timestep_fs"]
    chunk_steps = int(round(float(row["production_chunk_ns"]) * 1_000_000.0 / timestep_fs))
    metric_steps = int(round(float(row["online_metric_interval_ps"]) * 1000.0 / timestep_fs))
    checkpoint_steps = int(round(float(row["checkpoint_interval_ps"]) * 1000.0 / timestep_fs))
    solute_steps = int(round(float(row["solute_coordinate_interval_ps"]) * 1000.0 / timestep_fs))
    full_steps = int(round(float(row["full_system_coordinate_interval_ps"]) * 1000.0 / timestep_fs))
    if chunk_steps % metric_steps or chunk_steps % checkpoint_steps:
        raise RuntimeError("chunk length must be divisible by metric and checkpoint intervals")

    chunk_dir = run_dir / "chunks" / f"chunk_{chunk_index:04d}"
    if chunk_dir.exists() and not (chunk_dir / "chunk_complete_v01.json").exists():
        shutil.rmtree(chunk_dir)
    chunk_dir.mkdir(parents=True, exist_ok=True)
    solute_part = chunk_dir / "solute_50ps_v01.dcd.part"
    full_part = chunk_dir / "full_system_1ns_v01.dcd.part"
    simulation.reporters = [
        DCDReporter(
            str(solute_part),
            solute_steps,
            enforcePeriodicBox=False,
            atomSubset=solute_atom_indices(simulation.topology),
        ),
        DCDReporter(str(full_part), full_steps, enforcePeriodicBox=True),
    ]

    rows: list[dict[str, object]] = []
    working_checkpoint = run_dir / "working_checkpoint_v01.chk"
    chunk_start = time.perf_counter()
    steps_done = 0
    while steps_done < chunk_steps:
        count = min(metric_steps, chunk_steps - steps_done)
        simulation.step(count)
        steps_done += count
        state = simulation.context.getState(
            getPositions=True,
            getEnergy=(steps_done % checkpoint_steps == 0),
            enforcePeriodicBox=False,
        )
        positions_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        metrics = geometry_metrics(groups, reference_nm, positions_nm, row["pose_id"])
        energy = ""
        if steps_done % checkpoint_steps == 0:
            energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not math.isfinite(float(energy)):
                raise RuntimeError("non-finite potential energy during production")
            atomic_checkpoint(simulation, working_checkpoint)
        rows.append(
            {
                "run_id": row["run_id"],
                "chunk_index": chunk_index,
                "production_time_ps": (
                    (chunk_index - 1) * float(row["production_chunk_ns"]) * 1000.0
                    + steps_done * timestep_fs / 1000.0
                ),
                "potential_energy_kJ_mol": energy,
                **metrics,
            }
        )

    simulation.reporters = []
    if not solute_part.exists() or not full_part.exists():
        raise RuntimeError("trajectory reporters did not create both chunk outputs")
    solute_path = chunk_dir / "solute_50ps_v01.dcd"
    full_path = chunk_dir / "full_system_1ns_v01.dcd"
    os.replace(solute_part, solute_path)
    os.replace(full_part, full_path)
    metrics_path = chunk_dir / "online_metrics_10ps_v01.tsv"
    write_tsv_atomic(metrics_path, rows)
    end_checkpoint = chunk_dir / "end_checkpoint_v01.chk"
    atomic_checkpoint(simulation, end_checkpoint)
    if working_checkpoint.exists():
        working_checkpoint.unlink()
    end_state = simulation.context.getState(
        getPositions=True,
        getVelocities=True,
        getEnergy=True,
        getParameters=True,
        enforcePeriodicBox=False,
    )
    end_state_path = chunk_dir / "end_state_v01.xml.gz"
    atomic_write_gzip_text(end_state_path, XmlSerializer.serialize(end_state))
    artifacts = [solute_path, full_path, metrics_path, end_checkpoint, end_state_path]
    elapsed = time.perf_counter() - chunk_start
    result = {
        "run_id": row["run_id"],
        "chunk_index": chunk_index,
        "completed_production_ns": chunk_index * float(row["production_chunk_ns"]),
        "evidence_class": EVIDENCE_PRODUCTION,
        "elapsed_s": elapsed,
        "ns_per_day": float(row["production_chunk_ns"]) / elapsed * 86400.0,
        "timestamp_utc": utc_now(),
        "artifact_sha256": {path.name: sha256(path) for path in artifacts},
    }
    atomic_write_json(chunk_dir / "chunk_complete_v01.json", result)
    return result


def write_run_status(
    run_dir: Path,
    row: dict[str, str],
    completed_chunks: int,
    target_ns: int,
    status: str,
) -> None:
    atomic_write_json(
        run_dir / "run_status_v01.json",
        {
            "run_id": row["run_id"],
            "status": status,
            "completed_chunks": completed_chunks,
            "completed_production_ns": completed_chunks * float(row["production_chunk_ns"]),
            "target_ns": target_ns,
            "evidence_class": EVIDENCE_PRODUCTION,
            "timestamp_utc": utc_now(),
        },
    )


def run_production(row: dict[str, str], args: argparse.Namespace) -> None:
    minimum = int(row["minimum_production_ns"])
    extension = int(row["extension_target_ns"])
    if args.target_ns not in {minimum, extension}:
        raise GateBlocked(f"target-ns must be registered minimum/extension: {minimum} or {extension}")
    run_dir = args.output_root / row["run_id"]
    run_dir.mkdir(parents=True, exist_ok=True)
    simulation, groups, reference_nm = build_and_equilibrate_production(row, args, run_dir)
    completed = complete_chunks(run_dir)
    completed_count = resume_checkpoint(simulation, run_dir, completed)
    target_chunks = int(round(args.target_ns / float(row["production_chunk_ns"])))
    if completed_count >= target_chunks:
        write_run_status(run_dir, row, completed_count, args.target_ns, "TARGET_COMPLETE")
        print(f"{row['run_id']}: already complete at {completed_count} ns")
        return
    write_run_status(run_dir, row, completed_count, args.target_ns, "RUNNING")
    for chunk_index in range(completed_count + 1, target_chunks + 1):
        result = run_one_chunk(
            simulation, groups, reference_nm, row, run_dir, chunk_index
        )
        write_run_status(run_dir, row, chunk_index, args.target_ns, "RUNNING")
        print(
            f"{row['run_id']} chunk {chunk_index}/{target_chunks}: "
            f"{result['ns_per_day']:.2f} ns/day",
            flush=True,
        )
    write_run_status(run_dir, row, target_chunks, args.target_ns, "TARGET_COMPLETE")


def run_benchmark(row: dict[str, str], args: argparse.Namespace) -> None:
    require_candidate_runtime()
    if not all_qa_pass(DRY_BUILD_QA):
        raise GateBlocked("12-cell formal dry-build QA is absent or failed")
    payload = build_formal_system(row)
    modeller = payload["modeller"]
    system = payload["system"]
    groups = payload["groups"]
    barostat = payload["barostat"]
    simulation, integrator, properties = make_simulation(
        modeller.topology,
        system,
        temperature_K=50.0,
        timestep_fs=BUILD["equilibration_timestep_fs"],
        seed=int(row["velocity_seed"]),
        platform_name=args.platform,
        threads=args.threads,
        device_index=args.device_index,
        precision=args.precision,
    )
    simulation.context.setPositions(modeller.positions)
    reference_nm = np.asarray(modeller.positions.value_in_unit(unit.nanometer))
    equilibrate(simulation, integrator, barostat, groups, reference_nm, row)
    steps = int(round(args.benchmark_ps * 1000.0 / BUILD["production_timestep_fs"]))
    start = time.perf_counter()
    simulation.step(steps)
    elapsed = time.perf_counter() - start
    state = simulation.context.getState(getPositions=True, getEnergy=True)
    positions_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    metrics = geometry_metrics(groups, reference_nm, positions_nm, row["pose_id"])
    checks = integrity_checks(metrics)
    checks["finite_energy"] = math.isfinite(
        state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    checks["CUDA_platform"] = simulation.context.getPlatform().getName() == "CUDA"
    simulated_ns = args.benchmark_ps / 1000.0
    result = {
        "run_id": row["run_id"],
        "evidence_class": EVIDENCE_BENCHMARK,
        "formal_production_frames": 0,
        "forcefield_policy": FORCEFIELD_POLICY,
        "platform": simulation.context.getPlatform().getName(),
        "platform_properties": properties,
        "total_atoms": system.getNumParticles(),
        "benchmark_ps": args.benchmark_ps,
        "elapsed_s": elapsed,
        "ns_per_day": simulated_ns / elapsed * 86400.0,
        "checks": checks,
        "QA_pass": all(checks.values()),
        "final_geometry": metrics,
        "timestamp_utc": utc_now(),
    }
    atomic_write_json(args.benchmark_output, result)
    print(args.benchmark_output)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        choices=["gate-check", "dry-build", "benchmark", "production"],
        default="production",
    )
    parser.add_argument("--run-id")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--target-ns", type=int, default=100)
    parser.add_argument("--platform", choices=["auto", "CUDA", "CPU"], default="auto")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--device-index", default="0")
    parser.add_argument("--precision", choices=["single", "mixed", "double"], default="mixed")
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--dry-minimize-iterations", type=int, default=100)
    parser.add_argument("--dry-steps", type=int, default=100)
    parser.add_argument("--benchmark-ps", type=float, default=100.0)
    parser.add_argument("--benchmark-output", type=Path, default=BENCHMARK_JSON)
    args = parser.parse_args()
    if args.mode != "gate-check" and not args.run_id:
        parser.error("--run-id is required for dry-build, benchmark and production")
    if args.threads < 1 or args.dry_minimize_iterations < 0 or args.dry_steps < 0:
        parser.error("thread and dry-build controls must be non-negative")
    if args.benchmark_ps <= 0:
        parser.error("--benchmark-ps must be positive")
    if args.output_root is None:
        args.output_root = (
            DEFAULT_DRY_BUILD_ROOT if args.mode == "dry-build" else DEFAULT_PRODUCTION_ROOT
        )
    args.output_root = args.output_root.resolve()
    args.manifest = args.manifest.resolve()
    args.benchmark_output = args.benchmark_output.resolve()
    return args


def main() -> int:
    args = parse_args()
    try:
        require_parameter_authorization()
        if args.mode == "gate-check":
            require_full_production_preflight()
            print("GO")
            return 0
        row = select_run(args.manifest, args.run_id)
        if args.mode == "dry-build":
            run_dry_build(row, args)
        elif args.mode == "benchmark":
            run_benchmark(row, args)
        else:
            require_full_production_preflight()
            run_production(row, args)
        return 0
    except GateBlocked as exc:
        print(f"BLOCKED: {exc}", file=sys.stderr)
        return 64


if __name__ == "__main__":
    raise SystemExit(main())
