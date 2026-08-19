#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import math
import textwrap
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from matplotlib.transforms import Bbox

COLORS = {
    "teal": "#2F6F73",
    "blue": "#365F85",
    "orange": "#D47A3A",
    "orange_dark": "#B95845",
    "purple": "#78539A",
    "green": "#3E927B",
    "grey": "#8D989F",
    "light_grey": "#D9DEE2",
    "mid_grey": "#A9B1B6",
    "dark": "#26313A",
    "species": "#8C8F92",
}


def setup_style() -> None:
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 7.5,
        "axes.titlesize": 9.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 8,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.2,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })


def tree_layout(tree):
    terminals = tree.get_terminals()
    y = {tip: i for i, tip in enumerate(terminals)}
    x = tree.depths()
    if not x or max(x.values()) == 0:
        x = tree.depths(unit_branch_lengths=True)

    def calc_y(clade):
        if clade in y:
            return y[clade]
        vals = [calc_y(child) for child in clade.clades]
        y[clade] = float(np.mean(vals))
        return y[clade]

    calc_y(tree.root)
    return x, y, terminals


def draw_tree(ax, tree, branch_color_fn=None, linewidth=0.7):
    x, y, terminals = tree_layout(tree)

    def recur(clade):
        if clade.clades:
            child_ys = [y[ch] for ch in clade.clades]
            ax.plot([x[clade], x[clade]], [min(child_ys), max(child_ys)], color="#B9C0C4", lw=linewidth, zorder=1)
            for child in clade.clades:
                color = branch_color_fn(child) if branch_color_fn else "#7C858B"
                ax.plot([x[clade], x[child]], [y[child], y[child]], color=color, lw=linewidth, zorder=2)
                recur(child)
    recur(tree.root)
    return x, y, terminals


def panel_label(ax, label: str, x: float = -0.07) -> None:
    ax.text(x, 1.03, label, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")


def render_panel_a(ax, source: Path) -> None:
    trait = pd.read_csv(source / "Figure3a_MCRII_cluster_trait_source_data_v01.tsv", sep="\t")
    metrics = pd.read_csv(source / "Figure3a_full_tree_parsimony_summary_v01.tsv", sep="\t").set_index("metric")["value"]
    tree = Phylo.read(source / "Figure3a_MCRII_17_pruned_species_tree_v01.treefile", "newick")
    tree.ladderize()
    x, y, terminals = draw_tree(ax, tree, linewidth=0.65)
    max_x = max(x.values())
    info = trait.set_index("species_tree_tip")
    track_x1 = max_x * 1.08
    track_x2 = max_x * 1.27
    label_x = max_x * 1.40

    for tip in terminals:
        row = info.loc[tip.name]
        yy = y[tip]
        linked = bool(row["linked_HypA_present"])
        complete = bool(row["complete_MCRII_locus"])
        ax.scatter(track_x1, yy, s=20, facecolor=COLORS["purple"] if linked else "white",
                   edgecolor=COLORS["purple"] if linked else COLORS["grey"], linewidth=0.8, zorder=4)
        if complete:
            ax.scatter(track_x2, yy, s=15, marker="s", color=COLORS["dark"], zorder=4)
        else:
            ax.scatter(track_x2, yy, s=18, marker="x", color=COLORS["orange_dark"], linewidth=1.0, zorder=4)
        text_color = COLORS["purple"] if linked else COLORS["dark"]
        ax.text(label_x, yy, row["display_label"], va="center", ha="left", fontsize=5.4, color=text_color)

    ax.text(track_x1, -1.25, "HypA", ha="center", va="bottom", rotation=90, fontsize=4.8, fontweight="bold")
    ax.text(track_x2, -1.25, "Complete", ha="center", va="bottom", rotation=90, fontsize=4.8, fontweight="bold")
    ax.set_ylim(-1.8, len(terminals) - 0.2)
    ax.invert_yaxis()
    ax.set_xlim(-max_x * 0.02, max_x * 2.50)
    ax.axis("off")
    ax.set_title("Patchy distribution of linked HypA", loc="left", pad=6, fontsize=8.5)
    panel_label(ax, "a")

    stats = (
        f"17 MCRII+ clusters: 8 linked / 9 unlinked\n"
        f"Full 146-cluster tree: {int(metrics['full_tree_positive_islands'])} positive islands\n"
        f"Fitch minimum changes = {int(metrics['full_tree_Fitch_minimum_changes'])}\n"
        f"One-gain model implies {int(metrics['one_gain_implied_losses'])} losses"
    )
    ax.text(0.02, 0.005, stats, transform=ax.transAxes, ha="left", va="bottom", fontsize=5.5,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F6F7F8", edgecolor="#BCC4C8", linewidth=0.6))


def arrow_polygon(x0, x1, y, height, strand):
    length = x1 - x0
    head = min(max(length * 0.28, 0.12), 0.45)
    if strand == "+":
        return [(x0, y - height/2), (x1-head, y-height/2), (x1, y), (x1-head, y+height/2), (x0, y+height/2)]
    return [(x1, y - height/2), (x0+head, y-height/2), (x0, y), (x0+head, y+height/2), (x1, y+height/2)]


def render_panel_b(ax, source: Path) -> None:
    genes = pd.read_csv(source / "Figure3b_MCRII_15_synteny_source_data_v01.tsv", sep="\t")
    loci = pd.read_csv(source / "Figure3b_MCRII_15_locus_summary_v01.tsv", sep="\t")
    colors = {
        "electron_transfer_triple": COLORS["teal"],
        "linked_HypA": COLORS["purple"],
        "MCRII_core": COLORS["orange"],
        "mcrDG_fusion": COLORS["green"],
        "other": "#D6DBDE",
    }
    n = len(loci)
    for _, row in loci.iterrows():
        y = int(row["tree_order"])
        if bool(row["linked_HypA_present"]):
            ax.axhspan(y-0.47, y+0.47, color="#F3EFF7", zorder=0)
        label_color = COLORS["purple"] if bool(row["linked_HypA_present"]) else COLORS["dark"]
        ax.text(-8.18, y, row["display_label"], ha="right", va="center", fontsize=5.0, color=label_color)
        ax.scatter(-7.85, y, s=14, facecolor=COLORS["purple"] if bool(row["linked_HypA_present"]) else "white",
                   edgecolor=COLORS["purple"] if bool(row["linked_HypA_present"]) else COLORS["grey"], linewidth=0.7, zorder=5)

    for _, row in genes.iterrows():
        y = int(row["tree_order"])
        x0 = float(row["normalized_start_bp"]) / 1000
        x1 = float(row["normalized_end_bp"]) / 1000
        gene_class = row["gene_class"]
        poly = Polygon(arrow_polygon(x0, x1, y, 0.43, str(row["normalized_gene_strand"])), closed=True,
                       facecolor=colors[gene_class], edgecolor="#6F777C" if gene_class == "other" else "white",
                       linewidth=0.35, zorder=3)
        ax.add_patch(poly)
        label = str(row.get("gene_label", ""))
        if label and gene_class != "other" and abs(x1-x0) > 0.35:
            ax.text((x0+x1)/2, y, label, ha="center", va="center", fontsize=3.9,
                    color="white" if gene_class != "MCRII_core" else "white", zorder=4)

    ax.axvline(0, color="#59636A", lw=0.65, ls="--", zorder=1)
    ax.set_xlim(-8.6, 6.05)
    ax.set_ylim(-1.55, n-0.2)
    ax.invert_yaxis()
    ax.set_yticks([])
    ax.set_xlabel("Position relative to mcrB midpoint (kb)")
    ax.set_xticks(np.arange(-8, 7, 2))
    ax.grid(axis="x", color="#E5E8EA", lw=0.5, zorder=0)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.set_title("Architecture of 15 complete MCRII loci", loc="left", pad=6, fontsize=8.5)
    panel_label(ax, "b")
    legend_items = [
        Rectangle((0,0),1,1,facecolor=COLORS["teal"], label="Electron-transfer triple"),
        Rectangle((0,0),1,1,facecolor=COLORS["purple"], label="Linked HypA"),
        Rectangle((0,0),1,1,facecolor=COLORS["orange"], label="MCRII core"),
        Rectangle((0,0),1,1,facecolor=COLORS["green"], label="mcrDG fusion"),
        Rectangle((0,0),1,1,facecolor="#D6DBDE", edgecolor="#6F777C", label="Other ORF"),
    ]
    ax.legend(handles=legend_items, ncol=3, loc="upper left", bbox_to_anchor=(0.0, 0.995), frameon=False,
              handlelength=1.0, columnspacing=0.7, borderaxespad=0.15)
    ax.text(0.99, 0.025, "8/8 linked loci: HypA upstream and co-oriented; median gap ~1.26 kb",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.0, color=COLORS["purple"],
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#D1C4DC", linewidth=0.45))


def render_panel_c(ax, source: Path) -> None:
    registry = pd.read_csv(source / "Figure3c_HypA_haplotype_tree_tip_source_data_v01.tsv", sep="\t")
    summary = pd.read_csv(source / "Figure3c_HypA_family_summary_v01.tsv", sep="\t").set_index("metric")["value"]
    tree = Phylo.read(source / "Figure3c_K04651_HypA_tree_v01.treefile", "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass
    tree.ladderize()
    linked = set(registry.loc[registry.paralog_class == "linked", "haplotype_id"])
    linked_mrca = tree.common_ancestor(list(linked))
    linked_clades = set(linked_mrca.find_clades())
    def branch_color(clade):
        return COLORS["purple"] if clade in linked_clades else "#A4ABB0"
    x, y, terminals = draw_tree(ax, tree, branch_color_fn=branch_color, linewidth=0.55)
    max_x = max(x.values())
    for tip in terminals:
        if tip.name in linked:
            ax.scatter(x[tip], y[tip], s=8, color=COLORS["purple"], zorder=4)
            ax.text(max_x*1.015, y[tip], tip.name.replace("HYPA_LINKED_", ""), va="center", ha="left",
                    fontsize=4.8, color=COLORS["purple"])
        elif tip.name == "HYPA_CANON_HAP0041":
            ax.scatter(x[tip], y[tip], s=7, color=COLORS["blue"], zorder=4)
            ax.text(max_x*1.015, y[tip], "CANON HAP0041", va="center", ha="left", fontsize=4.5, color=COLORS["blue"])
    ax.set_xlim(-max_x*0.01, max_x*1.45)
    ax.set_ylim(-1, len(terminals))
    ax.invert_yaxis()
    ax.axis("off")
    ax.set_title("Distinct linked-HypA paralog clade", loc="left", pad=6, fontsize=8.5)
    panel_label(ax, "c")
    box = (
        f"Canonical OG0000680: {int(summary['canonical_proteins'])} proteins\n"
        f"Linked OG0002535: {int(summary['linked_proteins'])} proteins / {int(summary['linked_haplotypes'])} haplotypes\n"
        f"Linked clade support: {int(summary['linked_clade_SH_aLRT'])}/{int(summary['linked_clade_UFBoot'])}\n"
        f"16 linked genomes retain a canonical copy\n"
        f"Median paired identity: {100*float(summary['median_same_genome_sequence_identity']):.1f}%"
    )
    ax.text(0.01, 0.02, box, transform=ax.transAxes, ha="left", va="bottom", fontsize=5.8,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7F5FA", edgecolor="#B9A8C8", linewidth=0.6))


def render_panel_d(ax_track, ax, source: Path) -> None:
    scan = pd.read_csv(source / "Figure3d_sliding_window_ancestry_source_data_v01.tsv", sep="\t")
    parts = pd.read_csv(source / "Figure3d_component_partitions_v01.tsv", sep="\t")
    part_colors = {
        "triple_concat_cds": "#DCEBEC",
        "triple_HypA_intergenic": "#E9E3F0",
        "HypA_cds": "#C8B4D8",
        "HypA_mcrB_intergenic": "#E9E3F0",
        "mcrB_cds": "#F4DDCF",
    }
    part_labels = {
        "triple_concat_cds": "Electron-transfer triple CDS",
        "triple_HypA_intergenic": "Triple-HypA\nintergenic",
        "HypA_cds": "HypA",
        "HypA_mcrB_intergenic": "HypA-mcrB\nintergenic",
        "mcrB_cds": "mcrB",
    }
    total = int(parts.alignment_end_1based.max())
    for _, row in parts.iterrows():
        x0 = row.alignment_start_1based - 1
        width = row.alignment_length
        ax_track.add_patch(Rectangle((x0, 0.15), width, 0.55, facecolor=part_colors[row.component],
                                     edgecolor="white", linewidth=0.8))
        ax_track.text(x0+width/2, 0.43, part_labels[row.component], ha="center", va="center", fontsize=5.2)
    ax_track.set_xlim(0, total)
    ax_track.set_ylim(0, 1)
    ax_track.axis("off")
    ax_track.set_title("Mosaic ancestry of the HypA-centred segment", loc="left", pad=3, fontsize=8.5)
    panel_label(ax_track, "d")

    lines = [
        ("rho_triple_concat_cds", "Triple CDS", COLORS["teal"]),
        ("rho_HypA_cds", "HypA CDS", COLORS["purple"]),
        ("rho_mcrB_cds", "mcrB CDS", COLORS["orange"]),
        ("rho_McrAB_protein", "McrAB protein", COLORS["orange_dark"]),
        ("rho_species", "Species tree", COLORS["species"]),
    ]
    for col, label, color in lines:
        ax.plot(scan.window_midpoint, scan[col], color=color, lw=1.0 if col != "rho_species" else 0.75,
                ls="-" if col != "rho_species" else "--", label=label, alpha=0.95)
    for _, row in parts.iloc[:-1].iterrows():
        ax.axvline(row.alignment_end_1based, color="#B5BCC0", lw=0.55, ls=":")
    best_color = {
        "triple_concat_cds": COLORS["teal"],
        "HypA_cds": COLORS["purple"],
        "mcrB_cds": COLORS["orange"],
        "McrAB_protein": COLORS["orange_dark"],
        "species": COLORS["species"],
    }
    for _, row in scan.iterrows():
        if pd.notna(row.best_reference):
            ax.scatter(row.window_midpoint, -0.015, s=3.5, color=best_color.get(row.best_reference, "#BBBBBB"), clip_on=False)
    ax.set_xlim(0, total)
    ax.set_ylim(-0.02, 1.03)
    ax.set_ylabel("Distance-matrix Spearman rho")
    ax.set_xlabel("Position in component-concatenated alignment (bp)")
    ax.grid(axis="y", color="#E4E7E9", lw=0.5)
    ax.legend(ncol=3, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.995), handlelength=1.2, columnspacing=0.7, borderaxespad=0.15)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.annotate("Triple-HypA interval tracks HypA\nRF=0.20; rho=0.884",
                xy=(3650, 0.88), xytext=(1950, 0.56), fontsize=5.5, color=COLORS["purple"],
                arrowprops=dict(arrowstyle="-", color=COLORS["purple"], lw=0.7),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#D1C4DC", lw=0.5))
    ax.annotate("HypA-mcrB interval shares HypA topology\nRF=0; rho=0.885",
                xy=(5800, 0.91), xytext=(4900, 0.47), fontsize=5.5, color=COLORS["purple"],
                arrowprops=dict(arrowstyle="-", color=COLORS["purple"], lw=0.7),
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#D1C4DC", lw=0.5))


def gene_arrow(ax, x0, x1, y, color, label, strand="+", height=0.18, fontsize=5.6):
    poly = Polygon(arrow_polygon(x0, x1, y, height, strand), closed=True, facecolor=color, edgecolor="white", linewidth=0.5)
    ax.add_patch(poly)
    if label:
        ax.text((x0+x1)/2, y, label, ha="center", va="center", color="white", fontsize=fontsize, fontweight="bold")


def render_panel_e(ax, source: Path) -> None:
    evidence = pd.read_csv(source / "Figure3e_evolutionary_model_evidence_v01.tsv", sep="\t")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Data-supported repeated-recruitment model", loc="left", pad=3, fontsize=8.8)
    panel_label(ax, "e", x=-0.05)

    # Donor/recipient components.
    gene_arrow(ax, 0.04, 0.15, 0.73, COLORS["teal"], "ET-1")
    gene_arrow(ax, 0.15, 0.27, 0.73, COLORS["teal"], "ET-2")
    gene_arrow(ax, 0.27, 0.39, 0.73, COLORS["teal"], "ET-3")
    ax.text(0.215, 0.87, "Lineage-native electron-transfer module", ha="center", va="center", fontsize=6.3, fontweight="bold")

    donor = FancyBboxPatch((0.42, 0.62), 0.16, 0.22, boxstyle="round,pad=0.018", facecolor="#E9E1F0",
                           edgecolor=COLORS["purple"], linewidth=1.0)
    ax.add_patch(donor)
    ax.text(0.50, 0.76, "Conserved flank", ha="center", fontsize=5.6, color=COLORS["purple"])
    ax.text(0.50, 0.70, "linked HypA", ha="center", fontsize=7.0, fontweight="bold", color=COLORS["purple"])
    ax.text(0.50, 0.65, "Conserved flank", ha="center", fontsize=5.6, color=COLORS["purple"])
    ax.annotate("repeated recruitment", xy=(0.50, 0.57), xytext=(0.50, 0.48), ha="center", va="center",
                fontsize=6.0, color=COLORS["purple"], fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color=COLORS["purple"], lw=1.1))

    gene_arrow(ax, 0.63, 0.72, 0.73, COLORS["orange"], "mcrB")
    gene_arrow(ax, 0.72, 0.80, 0.73, COLORS["orange"], "mcrD")
    gene_arrow(ax, 0.80, 0.88, 0.73, COLORS["orange"], "mcrG")
    gene_arrow(ax, 0.88, 0.98, 0.73, COLORS["orange"], "mcrA")
    ax.text(0.805, 0.87, "Pre-existing MCRII recipient locus", ha="center", va="center", fontsize=6.3, fontweight="bold")

    # Final linked locus.
    y = 0.34
    gene_arrow(ax, 0.10, 0.19, y, COLORS["teal"], "ET-1")
    gene_arrow(ax, 0.19, 0.28, y, COLORS["teal"], "ET-2")
    gene_arrow(ax, 0.28, 0.37, y, COLORS["teal"], "ET-3")
    ax.add_patch(Rectangle((0.37, y-0.09), 0.055, 0.18, facecolor="#E9E1F0", edgecolor="none"))
    gene_arrow(ax, 0.425, 0.52, y, COLORS["purple"], "HypA")
    ax.add_patch(Rectangle((0.52, y-0.09), 0.055, 0.18, facecolor="#E9E1F0", edgecolor="none"))
    gene_arrow(ax, 0.575, 0.67, y, COLORS["orange"], "mcrB")
    gene_arrow(ax, 0.67, 0.76, y, COLORS["orange"], "mcrD")
    gene_arrow(ax, 0.76, 0.85, y, COLORS["orange"], "mcrG")
    gene_arrow(ax, 0.85, 0.95, y, COLORS["orange"], "mcrA")
    ax.text(0.525, 0.20, "Repeatedly assembled linked locus", ha="center", fontsize=7.0, fontweight="bold")

    supported = [
        "Linked HypA forms a restricted monophyletic family",
        "Both flanking non-coding intervals retain HypA-like history",
        "Triple and mcrB retain recipient/McrAB-associated histories",
    ]
    unsupported = [
        "Preassembled four-gene cassette transfer",
        "Whole MCRII-core cotransfer",
        "Target-site duplication or demonstrated transposase insertion",
    ]
    ax.text(0.02, 0.08, "Supported", color=COLORS["green"], fontweight="bold", fontsize=6.6, va="top")
    ax.text(0.135, 0.08, "\n".join(f"+ {s}" for s in supported), fontsize=4.8, va="top", linespacing=1.35)
    ax.text(0.59, 0.08, "Not supported", color=COLORS["orange_dark"], fontweight="bold", fontsize=6.2, va="top")
    ax.text(0.70, 0.08, "\n".join(f"- {s}" for s in unsupported), fontsize=4.7, va="top", linespacing=1.35)


def save_panel_crops(fig, panel_axes: dict[str, list], out_dir: Path) -> None:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for label, axes in panel_axes.items():
        boxes = [ax.get_tightbbox(renderer) for ax in axes]
        bbox = Bbox.union(boxes).expanded(1.035, 1.06)
        bbox_inches = bbox.transformed(fig.dpi_scale_trans.inverted())
        fig.savefig(out_dir / f"Figure3{label}_panel_v01.png", dpi=350, bbox_inches=bbox_inches, pad_inches=0.02)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    source = project / "source_data"
    outputs = project / "outputs"
    panels = outputs / "panels"
    outputs.mkdir(parents=True, exist_ok=True)
    panels.mkdir(parents=True, exist_ok=True)
    setup_style()

    fig = plt.figure(figsize=(7.35, 9.55), constrained_layout=False)
    gs = fig.add_gridspec(3, 2, width_ratios=[0.84, 1.46], height_ratios=[1.64, 1.50, 0.94],
                          left=0.055, right=0.985, top=0.975, bottom=0.045, hspace=0.31, wspace=0.34)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    dgs = gs[1, 1].subgridspec(2, 1, height_ratios=[0.23, 0.77], hspace=0.04)
    ax_dt = fig.add_subplot(dgs[0, 0])
    ax_d = fig.add_subplot(dgs[1, 0])
    ax_e = fig.add_subplot(gs[2, :])

    render_panel_a(ax_a, source)
    render_panel_b(ax_b, source)
    render_panel_c(ax_c, source)
    render_panel_d(ax_dt, ax_d, source)
    render_panel_e(ax_e, source)

    stem = "Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v01"
    fig.savefig(outputs / f"{stem}.pdf")
    fig.savefig(outputs / f"{stem}.svg")
    fig.savefig(outputs / f"{stem}.png", dpi=600)
    fig.savefig(outputs / f"{stem}_preview.png", dpi=180)
    save_panel_crops(fig, {"a": [ax_a], "b": [ax_b], "c": [ax_c], "d": [ax_dt, ax_d], "e": [ax_e]}, panels)
    plt.close(fig)


if __name__ == "__main__":
    main()
