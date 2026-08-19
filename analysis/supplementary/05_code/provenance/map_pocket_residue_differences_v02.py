#!/usr/bin/env python3
"""Map homologous site-1 pocket residues and quantify structural/contact differences."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_cofactor_refinement_v02 import (
    FORMAL_ROOT,
    OUTPUT_ROOT,
    RECEPTORS,
    WORK_ROOT,
    heavy_atoms,
    read_pdb_atoms,
    read_pdbqt_atoms,
    write_dataframe,
)


REFERENCE_RECEPTOR = "REP04"
REFERENCE_RESIDUES = (
    ("D", 337),
    ("D", 340),
    ("D", 449),
    ("D", 450),
    ("E", 361),
    ("E", 365),
    ("E", 367),
    ("F", 307),
)
BACKBONE_NAMES = {"N", "CA", "C", "O", "OXT"}


def residues(path: Path) -> dict[tuple[str, int], list[dict[str, object]]]:
    result: dict[tuple[str, int], list[dict[str, object]]] = {}
    for atom in read_pdb_atoms(path):
        if atom["record"] != "ATOM" or atom["element"] == "H":
            continue
        result.setdefault((str(atom["chain"]), int(atom["resid"])), []).append(atom)
    return result


def ca_coord(atoms: list[dict[str, object]]) -> np.ndarray:
    matches = [np.asarray(atom["coord"]) for atom in atoms if atom["name"] == "CA"]
    if len(matches) != 1:
        raise RuntimeError("Residue lacks a unique CA atom")
    return matches[0]


def sidechain_centroid(atoms: list[dict[str, object]]) -> np.ndarray:
    sidechain = [
        np.asarray(atom["coord"])
        for atom in atoms
        if atom["name"] not in BACKBONE_NAMES
    ]
    if not sidechain:
        return ca_coord(atoms)
    return np.mean(sidechain, axis=0)


def min_contact(
    residue_atoms: list[dict[str, object]], ligand_atoms: dict[str, dict[str, object]]
) -> tuple[float, float, str, str]:
    ligand = list(heavy_atoms(ligand_atoms).values())
    minimum = (math.inf, "", "")
    polar_minimum = math.inf
    for receptor_atom in residue_atoms:
        for ligand_atom in ligand:
            distance = float(
                np.linalg.norm(
                    np.asarray(receptor_atom["coord"]) - np.asarray(ligand_atom["coord"])
                )
            )
            if distance < minimum[0]:
                minimum = (distance, str(receptor_atom["name"]), str(ligand_atom["name"]))
            if receptor_atom["element"] in {"N", "O", "S"} and ligand_atom["element"] in {"N", "O"}:
                polar_minimum = min(polar_minimum, distance)
    return minimum[0], polar_minimum, minimum[1], minimum[2]


def main() -> int:
    protein_root = (
        WORK_ROOT
        / "phase8d1_run_layout_relaxed"
        / "Figure8_phase8a_PTE_setup_audit_v02"
        / "receptors"
    )
    candidates = pd.read_csv(
        OUTPUT_ROOT / "results" / "representative_pose_manifest_v02.tsv", sep="\t"
    ).set_index("receptor_id")
    proteins: dict[str, dict[tuple[str, int], list[dict[str, object]]]] = {}
    for receptor_id in RECEPTORS:
        proteins[receptor_id] = residues(
            protein_root / receptor_id / f"{receptor_id}_protein_only_v01.pdb"
        )

    reference = proteins[REFERENCE_RECEPTOR]
    rows: list[dict[str, object]] = []
    for group_index, key in enumerate(REFERENCE_RESIDUES, start=1):
        reference_atoms = reference[key]
        reference_ca = ca_coord(reference_atoms)
        reference_centroid = sidechain_centroid(reference_atoms)
        reference_resname = str(reference_atoms[0]["resname"])
        group_id = f"site_residue_{group_index:02d}"
        for receptor_id in RECEPTORS:
            candidates_in_chain = [
                (candidate_key, atoms)
                for candidate_key, atoms in proteins[receptor_id].items()
                if candidate_key[0] == key[0]
            ]
            matched_key, matched_atoms = min(
                candidates_in_chain,
                key=lambda item: float(np.linalg.norm(ca_coord(item[1]) - reference_ca)),
            )
            ca_distance = float(np.linalg.norm(ca_coord(matched_atoms) - reference_ca))
            if ca_distance > 4.0:
                raise RuntimeError(
                    f"No structural match within 4 A for {REFERENCE_RECEPTOR} {key} in {receptor_id}"
                )
            centroid_distance = float(
                np.linalg.norm(sidechain_centroid(matched_atoms) - reference_centroid)
            )
            pose_path = Path(candidates.loc[receptor_id, "vina_refined_pose_pdbqt"])
            ligand_atoms = read_pdbqt_atoms(pose_path)
            min_distance, polar_distance, receptor_atom, ligand_atom = min_contact(
                matched_atoms, ligand_atoms
            )
            rows.append(
                {
                    "site_residue_group": group_id,
                    "reference_receptor_id": REFERENCE_RECEPTOR,
                    "reference_chain": key[0],
                    "reference_resid": key[1],
                    "reference_resname": reference_resname,
                    "receptor_id": receptor_id,
                    "matched_chain": matched_key[0],
                    "matched_resid": matched_key[1],
                    "matched_resname": str(matched_atoms[0]["resname"]),
                    "matched_label": f"{matched_atoms[0]['resname']} {matched_key[0]}{matched_key[1]}",
                    "CA_displacement_vs_REP04_A": ca_distance,
                    "sidechain_centroid_displacement_vs_REP04_A": centroid_distance,
                    "selected_pose_min_distance_A": min_distance,
                    "selected_pose_min_polar_distance_A": polar_distance,
                    "closest_receptor_atom": receptor_atom,
                    "closest_ligand_atom": ligand_atom,
                    "selection_status": candidates.loc[receptor_id, "selection_status"],
                }
            )
    mapping = pd.DataFrame(rows)
    results_root = OUTPUT_ROOT / "results"
    write_dataframe(mapping, results_root / "pocket_residue_homology_map_v02.tsv")

    summary = (
        mapping.groupby(
            [
                "site_residue_group",
                "reference_chain",
                "reference_resid",
                "reference_resname",
            ],
            as_index=False,
        )
        .agg(
            matched_residue_types=("matched_resname", lambda values: ",".join(sorted(set(values)))),
            max_CA_displacement_A=("CA_displacement_vs_REP04_A", "max"),
            max_sidechain_centroid_displacement_A=(
                "sidechain_centroid_displacement_vs_REP04_A",
                "max",
            ),
            min_selected_pose_distance_A=("selected_pose_min_distance_A", "min"),
            max_selected_pose_distance_A=("selected_pose_min_distance_A", "max"),
        )
    )
    summary["selected_pose_distance_range_A"] = (
        summary.max_selected_pose_distance_A - summary.min_selected_pose_distance_A
    )
    summary["difference_priority_score"] = (
        summary.max_sidechain_centroid_displacement_A
        + summary.selected_pose_distance_range_A
    )
    summary = summary.sort_values("difference_priority_score", ascending=False)
    write_dataframe(summary, results_root / "pocket_residue_difference_summary_v02.tsv")

    state_metrics = pd.read_csv(
        WORK_ROOT
        / "source"
        / "Mb_MCR_six_structures_and_ligands_portable_v01"
        / "provenance"
        / "Figure7_state_metrics_v01.tsv",
        sep="\t",
    )
    refinement_status = pd.read_csv(
        results_root / "receptor_refinement_status_v02.tsv", sep="\t"
    )
    integrated = refinement_status.merge(
        state_metrics[
            [
                "representative_id",
                "consensus_bottleneck_median_A",
                "conditions_open_at_probe1_0A_consensus",
                "median_connected_volume_probe1_0A_A3",
            ]
        ],
        left_on="receptor_id",
        right_on="representative_id",
        validate="one_to_one",
    ).drop(columns="representative_id")
    write_dataframe(integrated, results_root / "integrated_access_accommodation_summary_v02.tsv")
    print("[PASS] Pocket residue mapping and access/accommodation integration complete")
    print(summary.head(8).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
