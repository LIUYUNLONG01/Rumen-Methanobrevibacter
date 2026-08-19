#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import shutil
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.patches import Polygon, Rectangle
from matplotlib.transforms import Bbox


def load_v01_renderer(path: Path):
    spec = importlib.util.spec_from_file_location("figure3_v01_renderer", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load v01 renderer: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def render_panel_b_v02(ax, source: Path, base) -> None:
    genes = pd.read_csv(source / "Figure3b_MCRII_15_synteny_source_data_v02.tsv", sep="\t")
    loci = pd.read_csv(source / "Figure3b_MCRII_15_locus_summary_v02.tsv", sep="\t")
    colors = {
        "electron_transfer_triple": base.COLORS["teal"],
        "linked_HypA": base.COLORS["purple"],
        "MCRII_core": base.COLORS["orange"],
        "other": "#D6DBDE",
    }
    n = len(loci)
    for _, row in loci.iterrows():
        y = int(row["tree_order"])
        if bool(row["linked_HypA_present"]):
            ax.axhspan(y - 0.47, y + 0.47, color="#F3EFF7", zorder=0)
        label_color = base.COLORS["purple"] if bool(row["linked_HypA_present"]) else base.COLORS["dark"]
        ax.text(-8.18, y, row["display_label"], ha="right", va="center", fontsize=5.0, color=label_color)
        ax.scatter(
            -7.85,
            y,
            s=14,
            facecolor=base.COLORS["purple"] if bool(row["linked_HypA_present"]) else "white",
            edgecolor=base.COLORS["purple"] if bool(row["linked_HypA_present"]) else base.COLORS["grey"],
            linewidth=0.7,
            zorder=5,
        )

    for _, row in genes.iterrows():
        y = int(row["tree_order"])
        x0 = float(row["normalized_start_bp"]) / 1000
        x1 = float(row["normalized_end_bp"]) / 1000
        gene_class = str(row["gene_class"])
        poly = Polygon(
            base.arrow_polygon(x0, x1, y, 0.43, str(row["normalized_gene_strand"])),
            closed=True,
            facecolor=colors[gene_class],
            edgecolor="#6F777C" if gene_class == "other" else "white",
            linewidth=0.35,
            zorder=3,
        )
        ax.add_patch(poly)
        label = str(row.get("gene_label", ""))
        if label and label != "nan" and gene_class != "other" and abs(x1 - x0) > 0.35:
            ax.text((x0 + x1) / 2, y, label, ha="center", va="center", fontsize=3.9, color="white", zorder=4)

    ax.axvline(0, color="#59636A", lw=0.65, ls="--", zorder=1)
    ax.set_xlim(-8.6, 6.05)
    ax.set_ylim(-1.55, n - 0.2)
    ax.invert_yaxis()
    ax.set_yticks([])
    ax.set_xlabel("Position relative to mcrB midpoint (kb)")
    ax.set_xticks(np.arange(-8, 7, 2))
    ax.grid(axis="x", color="#E5E8EA", lw=0.5, zorder=0)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.set_title("Architecture of 15 complete MCRII loci", loc="left", pad=6, fontsize=8.5)
    base.panel_label(ax, "b")
    legend_items = [
        Rectangle((0, 0), 1, 1, facecolor=base.COLORS["teal"], label="Electron-transfer triple"),
        Rectangle((0, 0), 1, 1, facecolor=base.COLORS["purple"], label="Linked HypA"),
        Rectangle((0, 0), 1, 1, facecolor=base.COLORS["orange"], label="MCRII core"),
        Rectangle((0, 0), 1, 1, facecolor="#D6DBDE", edgecolor="#6F777C", label="Other ORF"),
    ]
    ax.legend(
        handles=legend_items,
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.995),
        frameon=False,
        handlelength=1.0,
        columnspacing=0.7,
        borderaxespad=0.15,
    )
    ax.text(
        0.99,
        0.025,
        "CL0002/CL0029: separate mcrD and mcrG under genetic code 11",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=4.9,
        color=base.COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#C7CDD1", linewidth=0.45),
    )


def save_panel_crops(fig, panel_axes: dict[str, list], out_dir: Path) -> None:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for label, axes in panel_axes.items():
        boxes = [ax.get_tightbbox(renderer) for ax in axes]
        bbox = Bbox.union(boxes).expanded(1.035, 1.06)
        bbox_inches = bbox.transformed(fig.dpi_scale_trans.inverted())
        fig.savefig(out_dir / f"Figure3{label}_panel_v02.png", dpi=350, bbox_inches=bbox_inches, pad_inches=0.02)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    bundle = args.project_dir.resolve()
    v01 = bundle.parent / "Figure03_HypA_recruitment_v01"
    base = load_v01_renderer(v01 / "scripts/311_render_Figure3_HypA_recruitment_v01.py")
    source = bundle / "source_data"
    outputs = bundle / "outputs"
    panels = outputs / "panels"
    outputs.mkdir(parents=True, exist_ok=True)
    panels.mkdir(parents=True, exist_ok=True)
    base.setup_style()

    # The v01 renderer uses fixed filenames. A temporary adapter lets unchanged panels
    # reuse the frozen implementation while panel a receives its corrected trait table.
    with tempfile.TemporaryDirectory(prefix="figure3_v02_") as tmp_name:
        adapter = Path(tmp_name)
        for path in source.iterdir():
            if path.is_file():
                shutil.copy2(path, adapter / path.name)
        shutil.copy2(
            source / "Figure3a_MCRII_cluster_trait_source_data_v02.tsv",
            adapter / "Figure3a_MCRII_cluster_trait_source_data_v01.tsv",
        )

        fig = plt.figure(figsize=(7.35, 9.55), constrained_layout=False)
        gs = fig.add_gridspec(
            3,
            2,
            width_ratios=[0.84, 1.46],
            height_ratios=[1.64, 1.50, 0.94],
            left=0.055,
            right=0.985,
            top=0.975,
            bottom=0.045,
            hspace=0.31,
            wspace=0.34,
        )
        ax_a = fig.add_subplot(gs[0, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 0])
        dgs = gs[1, 1].subgridspec(2, 1, height_ratios=[0.23, 0.77], hspace=0.04)
        ax_dt = fig.add_subplot(dgs[0, 0])
        ax_d = fig.add_subplot(dgs[1, 0])
        ax_e = fig.add_subplot(gs[2, :])

        base.render_panel_a(ax_a, adapter)
        render_panel_b_v02(ax_b, source, base)
        base.render_panel_c(ax_c, adapter)
        base.render_panel_d(ax_dt, ax_d, adapter)
        base.render_panel_e(ax_e, adapter)

        stem = "Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v02"
        fig.savefig(outputs / f"{stem}.pdf")
        fig.savefig(outputs / f"{stem}.svg")
        fig.savefig(outputs / f"{stem}.png", dpi=600)
        fig.savefig(outputs / f"{stem}_preview.png", dpi=180)
        save_panel_crops(fig, {"a": [ax_a], "b": [ax_b], "c": [ax_c], "d": [ax_dt, ax_d], "e": [ax_e]}, panels)
        plt.close(fig)


if __name__ == "__main__":
    main()
