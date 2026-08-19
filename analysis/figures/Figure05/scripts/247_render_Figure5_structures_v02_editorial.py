#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def load_v01_renderer(path: Path):
    spec = importlib.util.spec_from_file_location("figure5_structure_v01", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load structure renderer: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def render_ptm_editorial(project: Path, base, data) -> Path:
    _, model, _, rmap, residues, _, center, basis, transformed = data
    ss = base.load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fig = plt.figure(figsize=(8.4, 4.8), dpi=240)
    ax = fig.add_subplot(111, projection="3d")
    base.add_protein_cartoon(ax, residues, ss, center, basis)

    for position in base.PTM_POSITIONS:
        color = base.COLORS["purple"] if position == 452 else base.COLORS["gold"]
        base.add_residue_sticks(ax, rmap[position], center, basis, color, linewidth=2.7, sphere_size=18)
        point = base.transform_points(base.ca_xyz(rmap[position])[None, :], center, basis)[0]
        ax.scatter([point[0]], [point[1]], [point[2]], s=48, c=[color], edgecolors="white",
                   linewidths=0.65, depthshade=True)

    for chain_id, residue_number in [("A", 700), ("D", 800)]:
        ligand = {residue.seqid.num: residue for residue in model[chain_id]}.get(residue_number)
        if ligand is not None:
            base.add_ligand_sticks(ax, ligand, center, basis, linewidth=1.25, sphere_size=7)

    base.style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.30)
    fig.canvas.draw()
    label_positions = {
        257: (0.13, 0.80),
        271: (0.39, 0.94),
        400: (0.84, 0.77),
        445: (0.87, 0.37),
        450: (0.64, 0.08),
        452: (0.20, 0.15),
    }
    for position in base.PTM_POSITIONS:
        point = base.transform_points(base.ca_xyz(rmap[position])[None, :], center, basis)[0]
        base.projected_annotation(
            ax,
            point,
            base.PTM_LABELS[position],
            label_positions[position],
            base.COLORS["purple"] if position == 452 else "#9A5D13",
            fontsize=8.0,
        )

    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    output_dir = project / "outputs/structure_renders_v02_editorial"
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "Figure5a_1MRO_PTM_map_v02_editorial.png"
    fig.savefig(output, dpi=450, facecolor="white")
    plt.close(fig)
    return output


def render_fixed_editorial(project: Path, base, data) -> Path:
    _, _, _, rmap, residues, _, center, basis, transformed = data
    ss = base.load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fixed = pd.read_csv(project / "source_data/Figure5c_fixed_differences_structure_map_v01.tsv", sep="\t")
    mapped = fixed[fixed["mapped_to_1MRO"].astype(bool)].copy()

    fig = plt.figure(figsize=(7.6, 4.8), dpi=240)
    ax = fig.add_subplot(111, projection="3d")
    base.add_protein_cartoon(ax, residues, ss, center, basis)
    groups = [
        (mapped[~mapped["within_10_columns_of_PTM"].astype(bool)], base.COLORS["other"], 30),
        (
            mapped[
                mapped["within_10_columns_of_PTM"].astype(bool)
                & ~mapped["within_5_columns_of_PTM"].astype(bool)
            ],
            base.COLORS["gold"],
            56,
        ),
        (mapped[mapped["within_5_columns_of_PTM"].astype(bool)], base.COLORS["red"], 76),
    ]
    for rows, color, size in groups:
        points = []
        for value in rows["PDB_auth_position"].dropna():
            position = int(round(float(value)))
            if position in rmap and any(atom.name.strip() == "CA" for atom in rmap[position]):
                points.append(base.ca_xyz(rmap[position]))
        if points:
            transformed_points = base.transform_points(np.asarray(points), center, basis)
            ax.scatter(
                transformed_points[:, 0],
                transformed_points[:, 1],
                transformed_points[:, 2],
                s=size,
                c=color,
                edgecolors="white",
                linewidths=0.55,
                depthshade=True,
                alpha=0.99,
            )

    base.style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.34)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    output_dir = project / "outputs/structure_renders_v02_editorial"
    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "Figure5c_1MRO_fixed_differences_v02_editorial.png"
    fig.savefig(output, dpi=450, facecolor="white")
    plt.close(fig)
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description="Render coordinate-faithful Figure 5 editorial structure panels.")
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    base = load_v01_renderer(project / "scripts/240_render_Figure5_real3D_v01.py")
    base.setup_style()
    data = base.prepare_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    base.write_coordinate_audit(project, data)
    outputs = [render_ptm_editorial(project, base, data), render_fixed_editorial(project, base, data)]
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
