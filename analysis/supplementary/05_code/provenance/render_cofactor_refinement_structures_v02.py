#!/usr/bin/env python3
"""Render comparable, labelled F430/3-NOP pocket panels with open-source PyMOL."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from pymol import cmd


SCRIPT_PATH = Path(__file__).resolve()
FORMAL_ROOT = (
    Path.cwd() / "formal_vina_comparison_v01"
    if (Path.cwd() / "formal_vina_comparison_v01").is_dir()
    else SCRIPT_PATH.parents[1]
)
WORK_ROOT = FORMAL_ROOT.parent
OUTPUT_ROOT = FORMAL_ROOT / "cofactor_refinement_v02"
RECEPTOR_ROOT = (
    WORK_ROOT
    / "phase8d1_run_layout_relaxed"
    / "Figure8_phase8a_PTE_setup_audit_v02"
    / "receptors"
)
RECEPTORS = tuple(f"REP{index:02d}" for index in range(1, 7))
COLORS = {
    "protein": "#B9BEC6",
    "surface": "#D8DCE2",
    "f430_carbon": "#2A9D8F",
    "ligand_carbon": "#F28E2B",
    "oxygen": "#C73E3A",
    "nitrogen": "#2F5597",
    "sulfur": "#D6A400",
    "nickel": "#CC79A7",
    "gate": "#0072B2",
    "anchor": "#009E73",
    "wall": "#7B61A8",
    "distance": "#374151",
    "polar": "#009E73",
    "clash": "#B2182B",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def set_hex_color(name: str, value: str) -> None:
    value = value.lstrip("#")
    cmd.set_color(
        name,
        [int(value[index : index + 2], 16) / 255 for index in (0, 2, 4)],
    )


def initialize_colors() -> None:
    for name, value in COLORS.items():
        set_hex_color(name, value)


def common_settings() -> None:
    cmd.bg_color("white")
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_color", "black")
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.58)
    cmd.set("direct", 0.48)
    cmd.set("specular", 0.18)
    cmd.set("shininess", 18)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    cmd.set("stick_quality", 20)
    cmd.set("sphere_quality", 3)
    cmd.set("surface_quality", 1)
    cmd.set("label_font_id", 7)
    cmd.set("label_size", 10.5)
    cmd.set("label_outline_color", "white")
    cmd.set("label_shadow_mode", 0)
    cmd.set("dash_width", 2.5)
    cmd.set("dash_gap", 0.18)
    cmd.set("dash_length", 0.28)
    cmd.set("ray_opaque_background", 1)


def pdb_coord(line: str) -> tuple[float, float, float]:
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def ligand_atoms(path: Path) -> dict[str, tuple[float, float, float]]:
    atoms: dict[str, tuple[float, float, float]] = {}
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            atoms[line[12:16].strip()] = pdb_coord(line)
    return atoms


def nickel_coord(path: Path) -> tuple[float, float, float]:
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[12:16].strip().upper() == "NI":
            return pdb_coord(line)
    raise RuntimeError(f"Ni not found in {path}")


def distance(left: tuple[float, float, float], right: tuple[float, float, float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right, strict=True)))


def functional_atom(
    ligand_path: Path, f430_path: Path, family: str
) -> tuple[str, float]:
    atoms = ligand_atoms(ligand_path)
    ni = nickel_coord(f430_path)
    names = ("O3",) if family == "hydroxyl_toward_Ni" else ("O5", "O7", "O8")
    candidates = [(name, distance(atoms[name], ni)) for name in names if name in atoms]
    if not candidates:
        raise RuntimeError(f"No functional oxygen in {ligand_path}")
    return min(candidates, key=lambda item: item[1])


def lookup_one(rows: list[dict[str, str]], **criteria: object) -> dict[str, str]:
    matches = [
        row
        for row in rows
        if all(str(row[key]) == str(value) for key, value in criteria.items())
    ]
    if len(matches) != 1:
        raise RuntimeError(f"Expected one row for {criteria}, found {len(matches)}")
    return matches[0]


def mapped_residue(
    mapping: list[dict[str, str]], receptor_id: str, group: str
) -> dict[str, str]:
    return lookup_one(
        mapping,
        receptor_id=receptor_id,
        site_residue_group=group,
    )


def load_scene(receptor_id: str, ligand_path: Path, f430_path: Path) -> None:
    protein_path = RECEPTOR_ROOT / receptor_id / f"{receptor_id}_protein_only_v01.pdb"
    cmd.load(str(protein_path), "protein")
    cmd.load(str(f430_path), "f430")
    cmd.load(str(ligand_path), "ligand")
    cmd.remove("hydro")


def color_by_element(selection: str, carbon: str) -> None:
    cmd.color(carbon, f"{selection} and elem C")
    cmd.color("oxygen", f"{selection} and elem O")
    cmd.color("nitrogen", f"{selection} and elem N")
    cmd.color("sulfur", f"{selection} and elem S")


def residue_selection(name: str, row: dict[str, str]) -> str:
    selection = (
        f"protein and chain {row['matched_chain']} and resi {row['matched_resid']}"
    )
    cmd.select(name, selection)
    return selection


def label_residue(
    selection: str,
    text: str,
    color: str,
    position: tuple[float, float, float],
) -> None:
    cmd.label(f"{selection} and name CA", repr(text))
    cmd.set("label_color", color, f"{selection} and name CA")
    cmd.set("label_position", list(position), f"{selection} and name CA")


def prepare_scene(
    receptor_id: str,
    candidate: dict[str, str],
    mapping: list[dict[str, str]],
) -> tuple[str, float, dict[str, dict[str, str]]]:
    ligand_path = Path(candidate["vina_refined_pose_pdbqt"])
    f430_path = OUTPUT_ROOT / "inputs" / "f430_reference" / f"{receptor_id}_site1_F430_reference_v02.pdb"
    load_scene(receptor_id, ligand_path, f430_path)
    cmd.hide("everything", "all")

    mapped = {
        "gate": mapped_residue(mapping, receptor_id, "site_residue_02"),
        "wall": mapped_residue(mapping, receptor_id, "site_residue_03"),
        "anchor": mapped_residue(mapping, receptor_id, "site_residue_07"),
    }
    for key, row in mapped.items():
        residue_selection(key, row)
    cmd.select("key_residues", "gate or wall or anchor")
    cmd.select("nearby_residues", "byres (protein within 3.9 of ligand)")
    cmd.select(
        "local_backbone",
        "byres ((protein within 8.5 of (f430 and elem Ni)) or (protein within 6.0 of ligand))",
    )
    cmd.select("f430_focus", "f430 within 8.5 of (f430 and elem Ni)")

    cmd.show("cartoon", "local_backbone")
    cmd.color("protein", "local_backbone")
    cmd.set("cartoon_transparency", 0.72, "local_backbone")
    cmd.show("sticks", "nearby_residues")
    cmd.set("stick_radius", 0.115, "nearby_residues")
    cmd.set("stick_transparency", 0.26, "nearby_residues")
    color_by_element("nearby_residues", "protein")

    for key in ("gate", "wall", "anchor"):
        cmd.show("sticks", key)
        cmd.set("stick_radius", 0.19, key)
        cmd.set("stick_transparency", 0.0, key)
        color_by_element(key, key)

    cmd.show("sticks", "f430_focus and not elem Ni")
    cmd.set("stick_radius", 0.145, "f430_focus")
    cmd.set("stick_transparency", 0.06, "f430_focus")
    color_by_element("f430_focus", "f430_carbon")
    cmd.show("spheres", "f430 and elem Ni")
    cmd.set("sphere_scale", 0.68, "f430 and elem Ni")
    cmd.color("nickel", "f430 and elem Ni")

    cmd.show("sticks", "ligand")
    cmd.set("stick_radius", 0.24, "ligand")
    cmd.show("spheres", "ligand and (elem O or elem N)")
    cmd.set("sphere_scale", 0.28, "ligand and (elem O or elem N)")
    color_by_element("ligand", "ligand_carbon")

    atom_name, ni_distance = functional_atom(ligand_path, f430_path, candidate["pose_family"])
    cmd.distance(
        "ni_contact",
        "f430 and elem Ni",
        f"ligand and name {atom_name}",
    )
    cmd.hide("labels", "ni_contact")
    cmd.color("distance", "ni_contact")

    cmd.distance(
        "polar_contacts",
        "(gate or anchor) and (elem N or elem O or elem S)",
        "ligand and (elem N or elem O)",
        cutoff=3.5,
        mode=0,
    )
    cmd.hide("labels", "polar_contacts")
    cmd.color("polar", "polar_contacts")
    cmd.set("dash_width", 2.0, "polar_contacts")

    label_residue(
        "gate",
        f"{mapped['gate']['matched_resname'].title()} {mapped['gate']['matched_chain']}{mapped['gate']['matched_resid']}",
        "gate",
        (0.90, 0.80, 0.0),
    )
    label_residue(
        "anchor",
        f"{mapped['anchor']['matched_resname'].title()} {mapped['anchor']['matched_chain']}{mapped['anchor']['matched_resid']}",
        "anchor",
        (-1.20, 0.75, 0.0),
    )
    label_residue(
        "wall",
        f"{mapped['wall']['matched_resname'].title()} {mapped['wall']['matched_chain']}{mapped['wall']['matched_resid']}",
        "wall",
        (-0.30, 1.65, 0.0),
    )

    if receptor_id == "REP01":
        cmd.select("rep01_clash_ile", "protein and chain A and resi 146")
        cmd.select("rep01_clash_gly", "protein and chain F and resi 154")
        cmd.show("sticks", "rep01_clash_ile or rep01_clash_gly")
        color_by_element("rep01_clash_ile or rep01_clash_gly", "clash")
        cmd.set("stick_radius", 0.22, "rep01_clash_ile or rep01_clash_gly")
        label_residue("rep01_clash_ile", "Ile A146 (1.51 A)", "clash", (0.75, -0.55, 0.0))
        label_residue("rep01_clash_gly", "Gly F154 (1.68 A)", "clash", (-0.75, -0.55, 0.0))
        cmd.distance(
            "protein_clashes",
            "(protein and chain A and resi 146 and name O) or (protein and chain F and resi 154 and name CA)",
            "(ligand and name C1) or (ligand and name C2)",
            cutoff=1.8,
            mode=0,
        )
        cmd.hide("labels", "protein_clashes")
        cmd.color("clash", "protein_clashes")
        cmd.set("dash_width", 3.2, "protein_clashes")

    return atom_name, ni_distance, mapped


def reference_view(
    candidates: list[dict[str, str]], mapping: list[dict[str, str]]
) -> tuple[float, ...]:
    cmd.reinitialize()
    initialize_colors()
    common_settings()
    candidate = lookup_one(candidates, receptor_id="REP04")
    prepare_scene("REP04", candidate, mapping)
    cmd.orient("f430_focus or ligand or key_residues")
    cmd.turn("x", -19)
    cmd.turn("y", 26)
    cmd.turn("z", 7)
    cmd.zoom("f430_focus or ligand or key_residues", buffer=3.4)
    return tuple(cmd.get_view())


def render_panel(
    receptor_id: str,
    candidate: dict[str, str],
    mapping: list[dict[str, str]],
    paired: list[dict[str, str]],
    statuses: list[dict[str, str]],
    view: tuple[float, ...],
    output_dir: Path,
    width: int,
    height: int,
) -> dict[str, object]:
    cmd.reinitialize()
    initialize_colors()
    common_settings()
    atom_name, ni_distance, mapped = prepare_scene(receptor_id, candidate, mapping)
    cmd.set_view(view)

    output_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{receptor_id}_F430_3NOP_labelled_v02"
    cmd.png(
        str(output_dir / f"{stem}.png"),
        width=width,
        height=height,
        dpi=300,
        ray=1,
        quiet=1,
    )
    cmd.save(str(output_dir / f"{stem}.pse"))
    cmd.save(str(output_dir / f"{receptor_id}_selected_3NOP_v02.pdb"), "ligand")

    metrics = lookup_one(
        paired,
        receptor_id=receptor_id,
        scoring_function="vina",
        pose_family=candidate["pose_family"],
        conformer_rank=candidate["conformer_rank"],
    )
    status = lookup_one(statuses, receptor_id=receptor_id)
    return {
        "receptor_id": receptor_id,
        "display_label": candidate["display_label"],
        "selection_status": candidate["selection_status"],
        "pose_family": candidate["pose_family"],
        "conformer_rank": candidate["conformer_rank"],
        "functional_oxygen": atom_name,
        "functional_O_to_Ni_A": f"{ni_distance:.3f}",
        "ligand_F430_nonNi_min_A": f"{float(metrics['ligand_F430_nonNi_min_A']):.3f}",
        "vina_score_kcal_mol": f"{float(candidate['vina_after_total_kcal_mol']):.3f}",
        "vinardo_score_kcal_mol": f"{float(candidate['vinardo_after_total_kcal_mol']):.3f}",
        "vina_vinardo_pose_RMSD_A": f"{float(candidate['vina_vinardo_pose_RMSD_A']):.3f}",
        "strict_consensus_count_of_8": status["strict_consensus_count_of_8"],
        "gate_label": mapped["gate"]["matched_label"],
        "gate_pose_distance_A": f"{float(mapped['gate']['selected_pose_min_distance_A']):.3f}",
        "anchor_label": mapped["anchor"]["matched_label"],
        "anchor_pose_distance_A": f"{float(mapped['anchor']['selected_pose_min_distance_A']):.3f}",
        "wall_label": mapped["wall"]["matched_label"],
        "wall_pose_distance_A": f"{float(mapped['wall']['selected_pose_min_distance_A']):.3f}",
        "panel_png": str(output_dir / f"{stem}.png"),
        "session_pse": str(output_dir / f"{stem}.pse"),
        "ligand_pdb": str(output_dir / f"{receptor_id}_selected_3NOP_v02.pdb"),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=OUTPUT_ROOT / "figures" / "structure_panels",
    )
    parser.add_argument("--width", type=int, default=2200)
    parser.add_argument("--height", type=int, default=1700)
    # PyMOL forwards its own CLI flags through sys.argv when a Python file is run with -r.
    args, _ = parser.parse_known_args()

    candidates = read_tsv(OUTPUT_ROOT / "results" / "representative_pose_manifest_v02.tsv")
    mapping = read_tsv(OUTPUT_ROOT / "results" / "pocket_residue_homology_map_v02.tsv")
    paired = read_tsv(OUTPUT_ROOT / "results" / "paired_F430_effects_v02.tsv")
    statuses = read_tsv(OUTPUT_ROOT / "results" / "receptor_refinement_status_v02.tsv")
    view = reference_view(candidates, mapping)
    rows: list[dict[str, object]] = []
    for receptor_id in RECEPTORS:
        candidate = lookup_one(candidates, receptor_id=receptor_id)
        row = render_panel(
            receptor_id,
            candidate,
            mapping,
            paired,
            statuses,
            view,
            args.output_dir.resolve(),
            args.width,
            args.height,
        )
        rows.append(row)
        print(
            f"[RENDER] {receptor_id}: {row['functional_oxygen']}-Ni "
            f"{row['functional_O_to_Ni_A']} A; strict {row['strict_consensus_count_of_8']}/8"
        )
    write_tsv(
        OUTPUT_ROOT / "results" / "structure_panel_metrics_v02.tsv",
        rows,
    )
    print(f"[PASS] Six labelled structure panels: {args.output_dir.resolve()}")
    return 0


if __name__ == "__main__":
    main()
