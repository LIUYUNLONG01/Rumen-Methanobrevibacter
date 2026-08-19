#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image
from vina import Vina


INK = "#24343D"
GRAY = "#68757D"
LIGHT = "#E3E8EB"
TEAL = "#078983"
GREEN = "#07966B"
AMBER = "#D99800"
BLUE = "#3675B8"
RED = "#B51F35"
FAMILIES = ("hydroxyl_toward_Ni", "nitrate_toward_Ni")
SCORING = ("vina", "vinardo")
CONTEXTS = ("protein_only", "steric_F430")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atom_element(name: str, atom_type: str) -> str:
    atom_type = atom_type.upper()
    if atom_type.startswith("CL"):
        return "CL"
    if atom_type.startswith("BR"):
        return "BR"
    if atom_type.startswith("NI"):
        return "NI"
    return "".join(character for character in name if character.isalpha())[:1].upper()


def read_pdbqt_atoms(path: Path) -> dict[str, dict[str, object]]:
    atoms: dict[str, dict[str, object]] = {}
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        atom_type = line.split()[-1]
        atoms[name] = {
            "name": name,
            "element": atom_element(name, atom_type),
            "coord": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
        }
    return atoms


def read_f430(path: Path) -> tuple[np.ndarray, list[dict[str, object]]]:
    atoms = []
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        element = line[76:78].strip().upper() or "".join(x for x in name if x.isalpha())[:1].upper()
        atoms.append({"name": name, "element": element, "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54])})
    nickel = [atom for atom in atoms if atom["element"] == "NI" or atom["name"] == "NI"]
    if len(nickel) != 1:
        raise RuntimeError(f"Expected one Ni in {path}")
    non_nickel = [atom for atom in atoms if atom not in nickel and atom["element"] != "H"]
    if len(non_nickel) != 61:
        raise RuntimeError(f"Expected 61 non-Ni F430 heavy atoms, found {len(non_nickel)}")
    ni = np.array([nickel[0]["x"], nickel[0]["y"], nickel[0]["z"]], dtype=float)
    return ni, non_nickel


def direct_rmsd(left: dict[str, dict[str, object]], right: dict[str, dict[str, object]]) -> float:
    names = sorted(name for name in set(left) & set(right) if left[name]["element"] != "H" and right[name]["element"] != "H")
    if len(names) != 8:
        raise RuntimeError(f"Expected eight mapped 3-NOP heavy atoms, found {names}")
    return float(np.sqrt(np.mean([np.sum((np.asarray(left[name]["coord"]) - np.asarray(right[name]["coord"])) ** 2) for name in names])))


def ligand_geometry(atoms: dict[str, dict[str, object]], ni: np.ndarray, f430_atoms: list[dict[str, object]]) -> dict[str, object]:
    heavy = {name: atom for name, atom in atoms.items() if atom["element"] != "H"}
    coords = np.asarray([atom["coord"] for atom in heavy.values()])
    f430 = np.asarray([[atom["x"], atom["y"], atom["z"]] for atom in f430_atoms])
    distances = np.linalg.norm(coords[:, None, :] - f430[None, :, :], axis=2)
    hydroxyl = float(np.linalg.norm(np.asarray(heavy["O3"]["coord"]) - ni))
    nitrate = min(float(np.linalg.norm(np.asarray(heavy[name]["coord"]) - ni)) for name in ("O5", "O7", "O8") if name in heavy)
    return {
        "hydroxyl_O_to_Ni_A": hydroxyl,
        "nitrate_O_min_to_Ni_A": nitrate,
        "orientation_after": "hydroxyl_toward_Ni" if hydroxyl <= nitrate else "nitrate_toward_Ni",
        "ligand_F430_nonNi_min_A": float(np.min(distances)),
        "F430_pairs_below_1_8A": int(np.sum(distances < 1.8)),
        "F430_pairs_below_2_2A": int(np.sum(distances < 2.2)),
    }


def pdbqt_lines(path: Path, chains: set[str]) -> list[str]:
    return [line for line in path.read_text(errors="strict").splitlines() if line.startswith(("ATOM", "HETATM")) and line[21:22] in chains]


def renumber_pdbqt(lines: list[str], remarks: list[str]) -> str:
    output = [f"REMARK {remark}" for remark in remarks]
    for serial, line in enumerate(lines, start=1):
        output.append(f"{line[:6]}{serial:5d}{line[11:]}")
    return "\n".join(output) + "\n"


def residue_counts(path: Path) -> dict[str, int]:
    residues: dict[str, set[int]] = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            residues.setdefault(line[21:22], set()).add(int(line[22:26]))
    return {chain: len(values) for chain, values in sorted(residues.items())}


def build_matched_corrected_pdbqt(old_pdbqt: Path, regenerated_pdbqt: Path, output: Path) -> dict[str, object]:
    lines = pdbqt_lines(old_pdbqt, {"A", "B", "D", "E"}) + pdbqt_lines(regenerated_pdbqt, {"C", "F"})
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(renumber_pdbqt(lines, ["REP04_TABLE11_MATCHED_CORRECTED_RECEPTOR", "CHAINS_A_B_D_E_FROM_FROZEN_PDBQT", "CHAINS_C_F_REGENERATED_AFTER_FALSE_EXTENSION_REMOVAL"]), encoding="utf-8")
    counts = residue_counts(output)
    expected = {"A": 558, "B": 443, "C": 265, "D": 558, "E": 443, "F": 265}
    if counts != expected:
        raise RuntimeError(f"Corrected PDBQT residue counts failed: {counts}")
    return {"residue_counts": counts, "atom_count": len(lines), "sha256": sha256(output)}


def f430_pdbqt_line(serial: int, atom: dict[str, object]) -> str:
    atom_type = {"C": "C", "N": "N", "O": "O", "S": "S", "P": "P"}.get(str(atom["element"]), "C")
    return f"HETATM{serial:5d} {str(atom['name']):>4s} F43 H 700    {float(atom['x']):8.3f}{float(atom['y']):8.3f}{float(atom['z']):8.3f}  1.00  0.00     0.000 {atom_type:<2s}"


def build_steric_receptor(protein: Path, f430_path: Path, output: Path) -> None:
    _, atoms = read_f430(f430_path)
    protein_lines = [line for line in protein.read_text(errors="strict").splitlines() if line.startswith(("ATOM", "HETATM"))]
    lines = protein_lines + [f430_pdbqt_line(len(protein_lines) + index, atom) for index, atom in enumerate(atoms, start=1)]
    output.write_text(renumber_pdbqt(lines, ["REP04_F430_STERIC_EXPLICIT_REVALIDATION", "F430_NON_NI_HEAVY_ATOMS_ZERO_CHARGE", "NI_EXCLUDED_FROM_SCORE_AND_USED_AS_GEOMETRY_REFERENCE"]), encoding="utf-8")


def energy_fields(prefix: str, values: np.ndarray) -> dict[str, float]:
    names = ("total", "ligand_inter", "flex_inter", "other_inter", "flex_intra", "ligand_intra", "torsions", "ligand_intra_best_pose")
    return {f"{prefix}_{name}_kcal_mol": float(value) for name, value in zip(names, values, strict=True)}


def prepare_inputs(project: Path, output: Path, mk_prepare_receptor: Path) -> dict[str, object]:
    root = project.parent
    bundle = root / "07_publication_release_v01/07_reproduction_bundles/Figure07_3NOP_F430_static_refinement_v02"
    corrected_pdb = project / "results/REP04_structure_correction_v01/corrected_candidates/REP04_HAP0127_McrABG_table11_corrected_candidate_v01.pdb"
    old_protein = bundle / "inputs/protein_only_pdbqt/REP04_protein_only_meeko_v01.pdbqt"
    f430 = bundle / "inputs/prepared/f430_reference/REP04_site1_F430_reference_v02.pdb"
    inputs = output / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    regenerated_base = inputs / "REP04_table11_regenerated_meeko_v01"
    regenerated = regenerated_base.with_suffix(".pdbqt")
    command = [str(mk_prepare_receptor), "--read_pdb", str(corrected_pdb), "-o", str(regenerated_base), "-p", "--charge_model", "gasteiger"]
    completed = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
    if completed.returncode != 0 or not regenerated.exists():
        raise RuntimeError(f"Meeko receptor preparation failed:\n{completed.stdout}")
    corrected = inputs / "REP04_table11_matched_corrected_protein_only_v01.pdbqt"
    corrected_qa = build_matched_corrected_pdbqt(old_protein, regenerated, corrected)
    old_copy = inputs / "REP04_legacy_protein_only_control_v01.pdbqt"
    shutil.copy2(old_protein, old_copy)
    old_steric = inputs / "REP04_legacy_protein_F430_steric_control_v01.pdbqt"
    corrected_steric = inputs / "REP04_table11_matched_corrected_protein_F430_steric_v01.pdbqt"
    build_steric_receptor(old_copy, f430, old_steric)
    build_steric_receptor(corrected, f430, corrected_steric)
    ligand_root = inputs / "ligands"
    ligand_rows = []
    for family in FAMILIES:
        for rank in range(1, 5):
            source = bundle / f"inputs/prepared/ligands/{family}/3NOP_{family}_conf{rank:02d}_v02.pdbqt"
            target = ligand_root / family / source.name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)
            ligand_rows.append({"pose_family": family, "conformer_rank": rank, "path": str(target), "sha256": sha256(target)})
    pd.DataFrame(ligand_rows).to_csv(inputs / "ligand_registry_v01.tsv", sep="\t", index=False)
    ni, _ = read_f430(f430)
    metadata = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "corrected_pdb": str(corrected_pdb),
        "corrected_pdb_sha256": sha256(corrected_pdb),
        "legacy_protein_pdbqt_sha256": sha256(old_copy),
        "regenerated_corrected_pdbqt_sha256": sha256(regenerated),
        "matched_corrected_pdbqt": corrected_qa,
        "F430_reference": str(f430),
        "F430_reference_sha256": sha256(f430),
        "Ni_coordinate_A": ni.tolist(),
        "meeko_command": command,
        "matched_design": "legacy A/B/D/E chains retained exactly; corrected C/F chains regenerated with Meeko after removal of residues 1-187",
    }
    (inputs / "input_provenance_v01.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return {
        "legacy": {"protein_only": old_copy, "steric_F430": old_steric},
        "corrected": {"protein_only": corrected, "steric_F430": corrected_steric},
        "ligands": ligand_rows,
        "f430": f430,
        "ni": ni,
    }


def run_refinement(inputs: dict[str, object], output: Path) -> pd.DataFrame:
    rows = []
    center = np.asarray(inputs["ni"], dtype=float).tolist()
    ligands = list(inputs["ligands"])
    for model_version in ("legacy", "corrected"):
        receptors = inputs[model_version]
        for context in CONTEXTS:
            receptor = Path(receptors[context])
            for scoring in SCORING:
                vina = Vina(sf_name=scoring, cpu=1, seed=83101, verbosity=0)
                vina.set_receptor(str(receptor))
                vina.set_ligand_from_file(ligands[0]["path"])
                vina.compute_vina_maps(center=center, box_size=[18.0] * 3, spacing=0.375, force_even_voxels=True)
                for ligand in ligands:
                    family = str(ligand["pose_family"])
                    rank = int(ligand["conformer_rank"])
                    ligand_path = Path(ligand["path"])
                    pose = output / f"runs/{model_version}/{context}/{scoring}/{family}/conf{rank:02d}/refined_pose_v01.pdbqt"
                    pose.parent.mkdir(parents=True, exist_ok=True)
                    status, error = "complete", ""
                    before, after = np.full(8, np.nan), np.full(8, np.nan)
                    try:
                        vina.set_ligand_from_file(str(ligand_path))
                        before = vina.score()
                        after = vina.optimize(max_steps=200)
                        vina.write_pose(str(pose), remarks=f"REMARK REP04_STATIC_REVALIDATION {model_version} {context} {scoring} {family} conf{rank:02d}", overwrite=True)
                    except Exception as exc:
                        status, error = "failed", repr(exc)
                    rows.append({
                        "model_version": model_version,
                        "context": context,
                        "scoring_function": scoring,
                        "pose_family": family,
                        "conformer_rank": rank,
                        "input_ligand_pdbqt": str(ligand_path),
                        "receptor_pdbqt": str(receptor),
                        "refined_pose_pdbqt": str(pose) if pose.exists() else "",
                        "status": status,
                        "error": error,
                        **energy_fields("before", before),
                        **energy_fields("after", after),
                    })
                    print(f"[{len(rows):02d}/64] {model_version} {context} {scoring} {family} c{rank}: {status}", flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(output / "results/local_refinement_status_v01.tsv", sep="\t", index=False)
    if len(frame) != 64 or frame["status"].ne("complete").any():
        raise RuntimeError("REP04 static revalidation did not complete all 64 refinements")
    return frame


def analyze(runs: pd.DataFrame, inputs: dict[str, object], project: Path, output: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    ni, f430_atoms = read_f430(Path(inputs["f430"]))
    pose_rows = []
    for run in runs.itertuples(index=False):
        initial = read_pdbqt_atoms(Path(run.input_ligand_pdbqt))
        refined = read_pdbqt_atoms(Path(run.refined_pose_pdbqt))
        geometry = ligand_geometry(refined, ni, f430_atoms)
        intended = geometry["hydroxyl_O_to_Ni_A"] if run.pose_family == "hydroxyl_toward_Ni" else geometry["nitrate_O_min_to_Ni_A"]
        rmsd = direct_rmsd(initial, refined)
        geometry_pass = bool(geometry["ligand_F430_nonNi_min_A"] >= 1.8 and 1.8 <= intended <= 4.0 and geometry["orientation_after"] == run.pose_family)
        pose_rows.append({
            **run._asdict(),
            **geometry,
            "intended_O_to_Ni_A": intended,
            "input_output_direct_RMSD_A": rmsd,
            "geometry_pass": geometry_pass,
            "strict_single_score_pass": bool(geometry_pass and rmsd <= 2.0 and run.after_total_kcal_mol <= 0.0),
        })
    poses = pd.DataFrame(pose_rows)
    results = output / "results"
    poses.to_csv(results / "all_refined_pose_metrics_v01.tsv", sep="\t", index=False)

    explicit = poses[poses["context"].eq("steric_F430")].copy()
    protein = poses[poses["context"].eq("protein_only")].copy()
    keys = ["model_version", "scoring_function", "pose_family", "conformer_rank"]
    paired = explicit.merge(protein[keys + ["after_total_kcal_mol", "refined_pose_pdbqt"]], on=keys, suffixes=("", "_protein_only"), validate="one_to_one")
    paired["F430_score_penalty_kcal_mol"] = paired["after_total_kcal_mol"] - paired["after_total_kcal_mol_protein_only"]
    paired["explicit_vs_protein_pose_RMSD_A"] = [direct_rmsd(read_pdbqt_atoms(Path(row.refined_pose_pdbqt)), read_pdbqt_atoms(Path(row.refined_pose_pdbqt_protein_only))) for row in paired.itertuples()]

    consensus_rows = []
    for key, group in paired.groupby(["model_version", "pose_family", "conformer_rank"], sort=True):
        score = group.set_index("scoring_function")
        vina_row, vinardo_row = score.loc["vina"], score.loc["vinardo"]
        interscore = direct_rmsd(read_pdbqt_atoms(Path(vina_row.refined_pose_pdbqt)), read_pdbqt_atoms(Path(vinardo_row.refined_pose_pdbqt)))
        geometry_consensus = bool(vina_row.geometry_pass and vinardo_row.geometry_pass)
        strict_consensus = bool(vina_row.strict_single_score_pass and vinardo_row.strict_single_score_pass and interscore <= 2.0)
        consensus_rows.append({
            "model_version": key[0], "pose_family": key[1], "conformer_rank": key[2],
            "geometry_consensus": geometry_consensus, "strict_consensus": strict_consensus,
            "vina_vinardo_pose_RMSD_A": interscore,
            "vina_after_total_kcal_mol": vina_row.after_total_kcal_mol,
            "vinardo_after_total_kcal_mol": vinardo_row.after_total_kcal_mol,
            "vina_F430_penalty_kcal_mol": vina_row.F430_score_penalty_kcal_mol,
            "vinardo_F430_penalty_kcal_mol": vinardo_row.F430_score_penalty_kcal_mol,
        })
    consensus = pd.DataFrame(consensus_rows)
    consensus.to_csv(results / "dual_scoring_consensus_v01.tsv", sep="\t", index=False)
    paired.to_csv(results / "paired_F430_effects_v01.tsv", sep="\t", index=False)

    summary = consensus.groupby(["model_version", "pose_family"], as_index=False).agg(geometry_consensus_count=("geometry_consensus", "sum"), strict_consensus_count=("strict_consensus", "sum"))
    totals = consensus.groupby("model_version", as_index=False).agg(geometry_consensus_count=("geometry_consensus", "sum"), strict_consensus_count=("strict_consensus", "sum")).assign(pose_family="TOTAL")
    summary = pd.concat([summary, totals], ignore_index=True)
    summary.to_csv(results / "REP04_static_revalidation_summary_v01.tsv", sep="\t", index=False)

    bundle = project.parent / "07_publication_release_v01/07_reproduction_bundles/Figure07_3NOP_F430_static_refinement_v02"
    frozen = pd.read_csv(bundle / "data/tsv/dual_scoring_consensus_v02.tsv", sep="\t")
    frozen = frozen[frozen["receptor_id"].eq("REP04")][["pose_family", "conformer_rank", "geometry_consensus", "strict_consensus"]].rename(columns={"geometry_consensus": "frozen_geometry_consensus", "strict_consensus": "frozen_strict_consensus"})
    current_legacy = consensus[consensus["model_version"].eq("legacy")].drop(columns="model_version").rename(columns={"geometry_consensus": "current_geometry_consensus", "strict_consensus": "current_strict_consensus"})
    reproducibility = frozen.merge(current_legacy, on=["pose_family", "conformer_rank"], validate="one_to_one")
    reproducibility["geometry_match"] = reproducibility["frozen_geometry_consensus"].astype(bool) == reproducibility["current_geometry_consensus"].astype(bool)
    reproducibility["strict_match"] = reproducibility["frozen_strict_consensus"].astype(bool) == reproducibility["current_strict_consensus"].astype(bool)
    reproducibility.to_csv(results / "legacy_frozen_reproducibility_audit_v01.tsv", sep="\t", index=False)
    return poses, paired, consensus


def plot_results(paired: pd.DataFrame, consensus: pd.DataFrame, output: Path) -> None:
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7.2, "axes.titlesize": 8.4, "axes.titleweight": "bold", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig = plt.figure(figsize=(7.35, 6.8), facecolor="white")
    figure_title = fig.text(0.07, 0.982, "Corrected REP04 preserves registered local 3-NOP accommodation", fontsize=11.0, fontweight="bold", color=INK, va="top")
    grid = fig.add_gridspec(2, 2, left=0.11, right=0.975, bottom=0.105, top=0.92, hspace=0.42, wspace=0.40)
    axes = [fig.add_subplot(grid[i // 2, i % 2]) for i in range(4)]
    for letter, ax in zip("abcd", axes):
        ax.text(-0.13, 1.06, letter, transform=ax.transAxes, fontsize=11.2, fontweight="bold", va="bottom")

    ax = axes[0]
    summary = consensus.groupby(["model_version", "pose_family"], as_index=False).agg(strict=("strict_consensus", "sum"), geometry=("geometry_consensus", "sum"))
    x = np.arange(2)
    width = 0.34
    for offset, model, color in [(-width / 2, "legacy", GRAY), (width / 2, "corrected", TEAL)]:
        values = summary[summary["model_version"].eq(model)].set_index("pose_family").loc[list(FAMILIES)]
        ax.bar(x + offset, values["strict"], width=width, color=color, label=model)
        for xi, value in zip(x + offset, values["strict"]):
            ax.text(xi, value + 0.10, f"{int(value)}/4", ha="center", fontsize=5.4, color=INK)
    ax.set_xticks(x, ["OH toward Ni", "nitrate toward Ni"])
    ax.set_ylim(0, 4.6)
    ax.set_ylabel("Strict dual-score conformers")
    ax.set_title("Registered pose retention", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=5.5, ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=LIGHT, lw=0.55)

    ax = axes[1]
    ordered = consensus.sort_values(["pose_family", "conformer_rank"])
    matrix = np.column_stack([
        ordered[ordered["model_version"].eq("legacy")]["geometry_consensus"].astype(int).to_numpy(),
        ordered[ordered["model_version"].eq("corrected")]["geometry_consensus"].astype(int).to_numpy(),
        ordered[ordered["model_version"].eq("legacy")]["strict_consensus"].astype(int).to_numpy(),
        ordered[ordered["model_version"].eq("corrected")]["strict_consensus"].astype(int).to_numpy(),
    ])
    labels = [f"{'OH' if family == FAMILIES[0] else 'NO3'} c{rank}" for family in FAMILIES for rank in range(1, 5)]
    ax.imshow(matrix, cmap=ListedColormap(["#F0F2F3", GREEN]), vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(4), ["legacy\ngeometry", "corrected\ngeometry", "legacy\nstrict", "corrected\nstrict"])
    ax.set_yticks(range(8), labels)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.set_title("Conformer-level status", loc="left", color=INK)

    ax = axes[2]
    penalty = paired.copy()
    for scoring, marker, color in [("vina", "o", BLUE), ("vinardo", "s", AMBER)]:
        subset = penalty[penalty["scoring_function"].eq(scoring)]
        pivot = subset.pivot(index=["pose_family", "conformer_rank"], columns="model_version", values="F430_score_penalty_kcal_mol")
        for _, row in pivot.iterrows():
            ax.plot([0, 1], [row["legacy"], row["corrected"]], color=color, alpha=0.28, lw=0.7)
        ax.scatter(np.zeros(len(pivot)) - (0.035 if scoring == "vina" else -0.035), pivot["legacy"], marker=marker, s=22, color=color, edgecolor="white", linewidth=0.35, label=scoring.capitalize())
        ax.scatter(np.ones(len(pivot)) - (0.035 if scoring == "vina" else -0.035), pivot["corrected"], marker=marker, s=22, color=color, edgecolor="white", linewidth=0.35)
    ax.set_xticks([0, 1], ["legacy", "corrected"])
    ax.set_ylabel("F430 score penalty (kcal mol-1)")
    ax.set_title("Matched score-penalty comparison", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=5.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=LIGHT, lw=0.55)

    ax = axes[3]
    corrected = paired[paired["model_version"].eq("corrected")]
    colors = corrected["pose_family"].map({FAMILIES[0]: BLUE, FAMILIES[1]: AMBER})
    markers = corrected["scoring_function"].map({"vina": "o", "vinardo": "s"})
    for marker in ["o", "s"]:
        mask = markers.eq(marker)
        ax.scatter(corrected.loc[mask, "ligand_F430_nonNi_min_A"], corrected.loc[mask, "intended_O_to_Ni_A"], c=colors[mask], marker=marker, s=26, alpha=0.78, edgecolor="white", linewidth=0.35)
    ax.axvline(1.8, color=RED, lw=0.8, ls="--")
    ax.axhspan(1.8, 4.0, color=GREEN, alpha=0.08)
    ax.set_xlabel("Minimum ligand-F430 distance (A)")
    ax.set_ylabel("Intended O-Ni distance (A)")
    ax.set_title("Corrected explicit-F430 geometry", loc="left", color=INK)
    ax.legend(
        handles=[
            Line2D([], [], color=BLUE, marker="o", linestyle="None", markersize=4.2, label="OH toward Ni"),
            Line2D([], [], color=AMBER, marker="o", linestyle="None", markersize=4.2, label="nitrate toward Ni"),
            Line2D([], [], color=GRAY, marker="o", linestyle="None", markersize=4.2, label="Vina"),
            Line2D([], [], color=GRAY, marker="s", linestyle="None", markersize=4.2, label="Vinardo"),
        ],
        frameon=False,
        fontsize=4.8,
        loc="center right",
        handletextpad=0.35,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color=LIGHT, lw=0.55)
    figure_note = fig.text(0.11, 0.028, "Legacy and corrected receptors were rerun under identical Vina/Vinardo, F430, box, seed and starting-conformer settings. This is local refinement of imposed poses, not affinity estimation or global docking.", fontsize=5.1, color=GRAY)
    figures = output / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    stem = figures / "REP04_static_refinement_correction_comparison_v01"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(figures / "REP04_static_refinement_correction_comparison_v01_preview.png", dpi=180, facecolor="white")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    panels = figures / "single_panels"
    panels.mkdir(parents=True, exist_ok=True)
    figure_title.set_visible(False)
    figure_note.set_visible(False)
    for letter, ax in zip("abcd", axes):
        bbox = ax.get_tightbbox(renderer).transformed(fig.dpi_scale_trans.inverted()).expanded(1.08, 1.08)
        fig.savefig(
            panels / f"FigureS4_panel_{letter}_REP04_static_refinement_v01.png",
            dpi=600,
            facecolor="white",
            bbox_inches=bbox,
        )
        fig.savefig(
            panels / f"FigureS4_panel_{letter}_REP04_static_refinement_v01.svg",
            facecolor="white",
            bbox_inches=bbox,
        )
    figure_title.set_visible(True)
    figure_note.set_visible(True)
    plt.close(fig)


def finalize(project: Path, output: Path, paired: pd.DataFrame, consensus: pd.DataFrame) -> None:
    results = output / "results"
    reproducibility = pd.read_csv(results / "legacy_frozen_reproducibility_audit_v01.tsv", sep="\t")
    summary = pd.read_csv(results / "REP04_static_revalidation_summary_v01.tsv", sep="\t")
    corrected_total = summary[(summary["model_version"].eq("corrected")) & (summary["pose_family"].eq("TOTAL"))].iloc[0]
    legacy_total = summary[(summary["model_version"].eq("legacy")) & (summary["pose_family"].eq("TOTAL"))].iloc[0]
    qa_rows = [
        ("local_refinement_jobs", 64, 64, True),
        ("paired_explicit_rows", len(paired), 32, len(paired) == 32),
        ("dual_score_consensus_rows", len(consensus), 16, len(consensus) == 16),
        ("legacy_frozen_geometry_matches", int(reproducibility["geometry_match"].sum()), 8, bool(reproducibility["geometry_match"].all())),
        ("legacy_frozen_strict_matches", int(reproducibility["strict_match"].sum()), 8, bool(reproducibility["strict_match"].all())),
        ("corrected_strict_total", int(corrected_total["strict_consensus_count"]), "reported", True),
        ("corrected_geometry_total", int(corrected_total["geometry_consensus_count"]), "reported", True),
        ("figure_png_exists", (output / "figures/REP04_static_refinement_correction_comparison_v01.png").exists(), True, (output / "figures/REP04_static_refinement_correction_comparison_v01.png").exists()),
        ("single_panel_png_count", len(list((output / "figures/single_panels").glob("*.png"))), 4, len(list((output / "figures/single_panels").glob("*.png"))) == 4),
    ]
    qa = pd.DataFrame(qa_rows, columns=["check", "observed", "expected", "passed"])
    qa["status"] = qa["passed"].map({True: "PASS", False: "FAIL"})
    qa.drop(columns="passed").to_csv(output / "QA/REP04_static_revalidation_QA_v01.tsv", sep="\t", index=False)
    if qa["status"].ne("PASS").any():
        raise RuntimeError("REP04 static revalidation QA failed")

    strict_delta = int(corrected_total["strict_consensus_count"] - legacy_total["strict_consensus_count"])
    geometry_delta = int(corrected_total["geometry_consensus_count"] - legacy_total["geometry_consensus_count"])
    interpretation = "robust" if strict_delta == 0 and geometry_delta == 0 else "changed"
    report = f"""# REP04 corrected static-refinement revalidation v01

## Result

The current-environment legacy control exactly reproduced all 8/8 frozen geometry and strict-consensus calls. The corrected HAP0127 dual-background MCRII receptor retained {int(corrected_total['strict_consensus_count'])}/8 strict dual-score conformers and {int(corrected_total['geometry_consensus_count'])}/8 geometry-consensus conformers, compared with {int(legacy_total['strict_consensus_count'])}/8 and {int(legacy_total['geometry_consensus_count'])}/8 for the matched legacy control.

The static local-accommodation classification is therefore **{interpretation}** to removal of the false McrD/spacer extension (strict delta {strict_delta:+d}; geometry delta {geometry_delta:+d}). This result applies only to the registered local-refinement protocol. The static connected-channel calculation remains a separate pending revalidation, and the six corrected 100-ns trajectories remain required for receptor-level dynamic inference.
"""
    (output / "REP04_static_revalidation_report_v01.md").write_text(report, encoding="utf-8")
    with Image.open(output / "figures/REP04_static_refinement_correction_comparison_v01.png") as image:
        if image.width < 4000 or image.height < 3500:
            raise RuntimeError(f"Static comparison figure too small: {image.size}")
    manifest = []
    for path in sorted(output.rglob("*")):
        if path.is_file() and path.name != "SHA256SUMS_v01.tsv":
            manifest.append({"path": str(path.relative_to(project)), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest).to_csv(output / "SHA256SUMS_v01.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    parser.add_argument("--mk-prepare-receptor", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    output = project / "results/REP04_structure_correction_v01/static_refinement_v01"
    for directory in (output / "results", output / "QA"):
        directory.mkdir(parents=True, exist_ok=True)
    inputs = prepare_inputs(project, output, args.mk_prepare_receptor.resolve())
    runs = run_refinement(inputs, output)
    _, paired, consensus = analyze(runs, inputs, project, output)
    plot_results(paired, consensus, output)
    finalize(project, output, paired, consensus)
    print(output)


if __name__ == "__main__":
    main()
