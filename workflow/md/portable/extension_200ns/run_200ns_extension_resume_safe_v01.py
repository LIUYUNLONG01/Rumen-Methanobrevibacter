#!/usr/bin/env python3
"""Resume the registered production runners from PDB-serialized build topologies.

OpenMM's PDB writer stores the four-character F430 residue name as ``F43`` and,
with ``keepIds=False``, renumbers its chains and residues.  The production system
and checkpoint remain valid, but the historical runner's strict topology lookup
cannot recover the two logical F430 site labels on reload.  This wrapper patches
only that label lookup for checkpoint resume; no particles, forces, coordinates,
velocities, integrator parameters, or random seeds are changed.
"""

from __future__ import annotations

import argparse
import importlib
import os
import sys
from pathlib import Path


PROJECT_ROOT = os.environ.get("MBMCR_PROJECT_ROOT")
if not PROJECT_ROOT:
    raise RuntimeError("Set MBMCR_PROJECT_ROOT to the formal MD project root")
ROOT = Path(PROJECT_ROOT).expanduser().resolve()
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))


def parse_wrapper_args(argv: list[str]) -> tuple[str, list[str]]:
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--runner-kind", choices=("original", "corrected_REP04"), required=True)
    known, remaining = parser.parse_known_args(argv)
    return known.runner_kind, remaining


def main() -> int:
    runner_kind, remaining = parse_wrapper_args(sys.argv[1:])
    qualification = importlib.import_module("run_dual_f430_pose_family_qualification_v01")
    strict_identify = qualification.identify_f430_sites

    def resume_safe_identify_f430_sites(topology):
        try:
            return strict_identify(topology)
        except RuntimeError as strict_error:
            residues = []
            for residue in topology.residues():
                atom_names = {atom.name for atom in residue.atoms()}
                if residue.name == "F43" and {"NI", "N1", "N2", "N3", "N4"}.issubset(atom_names):
                    residues.append(residue)
            residues.sort(key=lambda residue: min(atom.index for atom in residue.atoms()))
            if len(residues) != 2:
                raise RuntimeError(
                    "Resume-safe F430 lookup failed after strict lookup: "
                    f"observed {len(residues)} serialized F43 residues"
                ) from strict_error
            first_names = [atom.name for atom in residues[0].atoms()]
            second_names = [atom.name for atom in residues[1].atoms()]
            if first_names != second_names or len(first_names) < 100:
                raise RuntimeError(
                    "Serialized F430 residues do not have matching complete atom signatures"
                ) from strict_error
            ligand_count = sum(residue.name == "3NP" for residue in topology.residues())
            if ligand_count != 1:
                raise RuntimeError(
                    f"Expected one serialized 3NP residue, observed {ligand_count}"
                ) from strict_error
            print(
                "RESUME_TOPOLOGY_LABEL_RECOVERY: mapped ordered serialized F43 residues "
                "to logical site1_H700 and site2_I800; physical topology unchanged",
                flush=True,
            )
            return {"site1_H700": residues[0], "site2_I800": residues[1]}

    qualification.identify_f430_sites = resume_safe_identify_f430_sites
    module_name = (
        "run_dual_pose_formal_production_GAFF2_v02"
        if runner_kind == "original"
        else "run_REP04_table11_corrected_production_v01"
    )
    runner = importlib.import_module(module_name)
    sys.argv = [sys.argv[0], *remaining]
    return int(runner.main())


if __name__ == "__main__":
    raise SystemExit(main())
