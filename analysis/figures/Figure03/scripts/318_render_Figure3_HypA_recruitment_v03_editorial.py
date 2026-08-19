#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Polygon, Rectangle


VERSION = "v03_editorial"
STEM = "Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial"


def load_v01_renderer(path: Path):
    spec = importlib.util.spec_from_file_location("figure3_v01_renderer", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load v01 renderer: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def as_bool(value) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def short_cluster(value: str) -> str:
    return str(value).rsplit("_", 1)[-1]


def panel_label(ax, label: str, x: float = -0.075, y: float = 1.025) -> None:
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=11.0,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="#111111",
        clip_on=False,
    )


def refine_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.3,
            "axes.titlesize": 8.4,
            "axes.titleweight": "bold",
            "axes.labelsize": 6.5,
            "xtick.labelsize": 5.5,
            "ytick.labelsize": 5.5,
            "legend.fontsize": 5.0,
            "axes.linewidth": 0.65,
            "lines.solid_capstyle": "round",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def rounded_note(ax, x, y, text, *, width=None, fontsize=4.7, edge="#B8A6C9", face="#FBF9FC", color="#26313A"):
    props = dict(boxstyle="round,pad=0.28", facecolor=face, edgecolor=edge, linewidth=0.65)
    if width is not None:
        text = "\n".join(text)
    return ax.text(x, y, text, transform=ax.transAxes, ha="left", va="bottom", fontsize=fontsize,
                   color=color, linespacing=1.35, bbox=props, zorder=10)


def safe_arrow_polygon(x0: float, x1: float, y: float, height: float, strand: str, head_max: float):
    length = max(abs(x1 - x0), 1e-9)
    head = min(length * 0.28, head_max)
    if strand == "+":
        return [
            (x0, y - height / 2),
            (x1 - head, y - height / 2),
            (x1, y),
            (x1 - head, y + height / 2),
            (x0, y + height / 2),
        ]
    return [
        (x1, y - height / 2),
        (x0 + head, y - height / 2),
        (x0, y),
        (x0 + head, y + height / 2),
        (x1, y + height / 2),
    ]


def render_panel_a(ax, source: Path, base) -> None:
    trait = pd.read_csv(source / "Figure3a_MCRII_cluster_trait_source_data_v02.tsv", sep="\t")
    tree = Phylo.read(source / "Figure3a_MCRII_17_pruned_species_tree_v01.treefile", "newick")
    tree.ladderize()
    x, y, terminals = base.draw_tree(ax, tree, linewidth=0.62)
    max_x = max(x.values())
    info = trait.set_index("species_tree_tip")

    label_x = max_x * 1.10
    hypa_x = max_x * 2.45
    complete_x = max_x * 2.78
    for tip in terminals:
        row = info.loc[tip.name]
        yy = y[tip]
        linked = as_bool(row["linked_HypA_present"])
        complete = as_bool(row["complete_MCRII_locus"])
        label = str(row["display_label"]).replace("  ", "   ")
        ax.text(label_x, yy, label, ha="left", va="center", fontsize=4.55, color="#26313A")
        ax.scatter(
            hypa_x,
            yy,
            s=18,
            facecolor=base.COLORS["purple"] if linked else "white",
            edgecolor=base.COLORS["purple"] if linked else "#7C858B",
            linewidth=0.75,
            zorder=5,
        )
        if complete:
            ax.scatter(complete_x, yy, s=13, marker="s", color="#242A2F", zorder=5)
        else:
            ax.scatter(complete_x, yy, s=19, marker="x", color="#B95845", linewidth=1.0, zorder=5)

    ax.text(hypa_x, -1.10, "HypA", ha="center", va="bottom", fontsize=4.8, fontweight="bold")
    ax.text(complete_x, -1.10, "Complete\nlocus", ha="center", va="bottom", fontsize=4.6,
            fontweight="bold", linespacing=0.95)

    legend_y = 18.0
    legend_x = max_x * 0.08
    ax.scatter(legend_x, legend_y, s=18, facecolor=base.COLORS["purple"], edgecolor=base.COLORS["purple"])
    ax.text(legend_x + max_x * 0.12, legend_y, "Linked HypA present", va="center", fontsize=4.45)
    ax.scatter(legend_x, legend_y + 1.05, s=18, facecolor="white", edgecolor="#7C858B", linewidth=0.75)
    ax.text(legend_x + max_x * 0.12, legend_y + 1.05, "Linked HypA absent", va="center", fontsize=4.45)
    ax.scatter(legend_x, legend_y + 2.10, s=13, marker="s", color="#242A2F")
    ax.text(legend_x + max_x * 0.12, legend_y + 2.10, "Complete locus", va="center", fontsize=4.45)
    ax.scatter(legend_x, legend_y + 3.15, s=19, marker="x", color="#B95845", linewidth=1.0)
    ax.text(legend_x + max_x * 0.12, legend_y + 3.15, "Incomplete locus", va="center", fontsize=4.45)

    stats = (
        "17 MCRII+ clusters: 8 linked / 9 unlinked\n"
        "15 complete loci used for architecture analysis\n"
        "................................................\n"
        "Patchy distribution argues against simple\n"
        "vertical inheritance; one gain implies many losses"
    )
    rounded_note(ax, 0.53, 0.016, stats, fontsize=4.35)

    ax.set_xlim(-max_x * 0.02, max_x * 3.05)
    ax.set_ylim(-1.75, 22.15)
    ax.invert_yaxis()
    ax.axis("off")
    ax.set_title("Patchy distribution of linked HypA", loc="left", pad=5)
    panel_label(ax, "a")


def render_panel_b(ax, source: Path, base) -> None:
    genes = pd.read_csv(source / "Figure3b_MCRII_15_synteny_source_data_v02.tsv", sep="\t")
    loci = pd.read_csv(source / "Figure3b_MCRII_15_locus_summary_v02.tsv", sep="\t")
    colors = {
        "electron_transfer_triple": base.COLORS["teal"],
        "linked_HypA": base.COLORS["purple"],
        "MCRII_core": base.COLORS["orange"],
        "other": "#D9DEE2",
    }

    for _, row in loci.iterrows():
        yy = int(row["tree_order"])
        linked = as_bool(row["linked_HypA_present"])
        if linked:
            ax.axhspan(yy - 0.45, yy + 0.45, color="#F3EFF7", zorder=0)
        ax.text(-8.20, yy, short_cluster(row["cluster_id"]), ha="right", va="center", fontsize=4.45,
                color="#26313A")
        ax.scatter(-7.92, yy, s=12.5, facecolor=base.COLORS["purple"] if linked else "white",
                   edgecolor=base.COLORS["purple"] if linked else "#8D989F", linewidth=0.65, zorder=5)

    for _, row in genes.iterrows():
        yy = int(row["tree_order"])
        x0 = float(row["normalized_start_bp"]) / 1000.0
        x1 = float(row["normalized_end_bp"]) / 1000.0
        gene_class = str(row["gene_class"])
        poly = Polygon(
            safe_arrow_polygon(x0, x1, yy, 0.40, str(row["normalized_gene_strand"]), 0.42),
            closed=True,
            facecolor=colors[gene_class],
            edgecolor="#8D989F" if gene_class == "other" else "white",
            linewidth=0.35,
            zorder=3,
        )
        ax.add_patch(poly)
        label = str(row.get("gene_label", ""))
        if label != "nan" and label and gene_class != "other" and abs(x1 - x0) >= 0.34:
            ax.text((x0 + x1) / 2, yy, label, ha="center", va="center", fontsize=3.45,
                    color="white", fontweight="bold", zorder=4)

    ax.axvline(0, color="#687177", linewidth=0.6, linestyle=(0, (2, 2)), zorder=1)
    ax.set_xlim(-8.55, 6.45)
    ax.set_ylim(-2.05, len(loci) + 0.70)
    ax.invert_yaxis()
    ax.set_yticks([])
    ax.set_xticks(np.arange(-8, 7, 2))
    ax.set_xlabel("Position relative to mcrB midpoint (kb)", labelpad=2)
    ax.grid(axis="x", color="#E7EAEC", linewidth=0.45, zorder=0)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)

    handles = [
        Patch(facecolor=base.COLORS["teal"], edgecolor="none", label="Electron-transfer triple"),
        Patch(facecolor=base.COLORS["purple"], edgecolor="none", label="Linked HypA"),
        Patch(facecolor=base.COLORS["orange"], edgecolor="none", label="MCRII core"),
        Patch(facecolor="#D9DEE2", edgecolor="#8D989F", linewidth=0.45, label="Other ORF"),
    ]
    ax.legend(handles=handles, ncol=4, loc="upper left", bbox_to_anchor=(0.0, 0.995), frameon=False,
              handlelength=1.15, columnspacing=0.75, borderaxespad=0.0)
    ax.text(
        0.99,
        0.014,
        "8/8 linked loci: HypA upstream and co-oriented; median gap approx. 1.26 kb",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=4.25,
        color=base.COLORS["purple"],
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#B9A8C8", linewidth=0.55),
        zorder=8,
    )
    ax.set_title("Architecture of 15 complete MCRII loci", loc="left", pad=5)
    panel_label(ax, "b", x=-0.07)


def render_panel_c(ax, source: Path, base) -> None:
    registry = pd.read_csv(source / "Figure3c_HypA_haplotype_tree_tip_source_data_v01.tsv", sep="\t")
    summary = pd.read_csv(source / "Figure3c_HypA_family_summary_v01.tsv", sep="\t").set_index("metric")["value"]
    tree = Phylo.read(source / "Figure3c_K04651_HypA_tree_v01.treefile", "newick")
    try:
        tree.root_at_midpoint()
    except Exception:
        pass
    tree.ladderize()
    linked = set(registry.loc[registry["paralog_class"].eq("linked"), "haplotype_id"])
    linked_mrca = tree.common_ancestor(list(linked))
    linked_clades = set(linked_mrca.find_clades())

    def branch_color(clade):
        return base.COLORS["purple"] if clade in linked_clades else "#A6AEB3"

    x, y, terminals = base.draw_tree(ax, tree, branch_color_fn=branch_color, linewidth=0.55)
    max_x = max(x.values())
    linked_items = []
    canonical_item = None
    for tip in terminals:
        yy = y[tip]
        if tip.name in linked:
            linked_items.append((tip, yy))
            ax.scatter(x[tip], yy, s=9, color=base.COLORS["purple"], zorder=4)
        elif tip.name == "HYPA_CANON_HAP0041":
            canonical_item = (tip, yy)
            ax.scatter(x[tip], yy, s=8, color=base.COLORS["blue"], zorder=4)
        else:
            ax.scatter(x[tip], yy, s=3.3, color="#AAB1B6", zorder=3)

    linked_items.sort(key=lambda item: item[1])
    label_ys = np.linspace(-0.4, 12.8, len(linked_items))
    for (tip, yy), label_y in zip(linked_items, label_ys):
        ax.plot([x[tip], max_x * 1.01, max_x * 1.055], [yy, yy, label_y], color=base.COLORS["purple"],
                linewidth=0.38, alpha=0.85, zorder=2)
        ax.text(max_x * 1.075, label_y, tip.name.replace("HYPA_LINKED_", ""), ha="left", va="center",
                fontsize=4.05, color=base.COLORS["purple"])

    if linked_items:
        bx = max_x * 1.47
        y0, y1 = label_ys[0] - 0.75, label_ys[-1] + 0.75
        ax.plot([bx, bx], [y0, y1], color=base.COLORS["purple"], linewidth=0.75)
        ax.plot([bx - max_x * 0.04, bx], [y0, y0], color=base.COLORS["purple"], linewidth=0.75)
        ax.plot([bx - max_x * 0.04, bx], [y1, y1], color=base.COLORS["purple"], linewidth=0.75)
        ax.text(bx + max_x * 0.05, (y0 + y1) / 2, "Linked\nHypA clade", ha="left", va="center",
                fontsize=5.0, color=base.COLORS["purple"], fontweight="bold", linespacing=1.0)

    if canonical_item is not None:
        tip, yy = canonical_item
        canonical_y = 15.6
        ax.plot([x[tip], max_x * 1.02, max_x * 1.055], [yy, yy, canonical_y], color=base.COLORS["blue"],
                linewidth=0.4, alpha=0.85)
        ax.text(max_x * 1.075, canonical_y, "canonical HAP0041", ha="left", va="center", fontsize=4.0,
                color=base.COLORS["blue"])

    stats = (
        f"Canonical OG0000680: {int(summary['canonical_proteins'])} proteins\n"
        f"Linked OG0002535: {int(summary['linked_proteins'])} proteins / "
        f"{int(summary['linked_haplotypes'])} haplotypes\n"
        f"Linked-clade support: {int(summary['linked_clade_SH_aLRT'])}/"
        f"{int(summary['linked_clade_UFBoot'])}\n"
        "16 linked genomes retain a canonical copy\n"
        f"Median paired identity: {100 * float(summary['median_same_genome_sequence_identity']):.1f}%"
    )
    rounded_note(ax, 0.50, 0.025, stats, fontsize=4.25)

    ax.set_xlim(-max_x * 0.02, max_x * 2.28)
    ax.set_ylim(-1.8, len(terminals) + 0.8)
    ax.invert_yaxis()
    ax.axis("off")
    ax.set_title("Distinct linked-HypA paralog clade", loc="left", pad=4)
    panel_label(ax, "c")


def render_panel_d(ax_track, ax, source: Path, base) -> None:
    scan = pd.read_csv(source / "Figure3d_sliding_window_ancestry_source_data_v01.tsv", sep="\t")
    parts = pd.read_csv(source / "Figure3d_component_partitions_v01.tsv", sep="\t")
    part_colors = {
        "triple_concat_cds": "#DCEBEC",
        "triple_HypA_intergenic": "#ECE6F2",
        "HypA_cds": base.COLORS["purple"],
        "HypA_mcrB_intergenic": "#ECE6F2",
        "mcrB_cds": "#F4C994",
    }
    part_labels = {
        "triple_concat_cds": "Electron-transfer\ntriple CDS",
        "triple_HypA_intergenic": "Triple-HypA\nintergenic",
        "HypA_cds": "HypA",
        "HypA_mcrB_intergenic": "HypA-mcrB\nintergenic",
        "mcrB_cds": "mcrB",
    }
    total = int(parts["alignment_end_1based"].max())
    display_end = total + 1650
    for _, row in parts.iterrows():
        x0 = int(row["alignment_start_1based"]) - 1
        width = int(row["alignment_length"])
        component = str(row["component"])
        ax_track.add_patch(Rectangle((x0, 0.08), width, 0.72, facecolor=part_colors[component],
                                     edgecolor="white", linewidth=0.75))
        ax_track.text(x0 + width / 2, 0.44, part_labels[component], ha="center", va="center",
                      fontsize=4.45, color="white" if component == "HypA_cds" else "#26313A",
                      fontweight="bold" if component == "HypA_cds" else "normal", linespacing=0.95)
    ax_track.set_xlim(0, display_end)
    ax_track.set_ylim(0, 1)
    ax_track.axis("off")
    ax_track.set_title("Mosaic ancestry of the HypA-centered segment", loc="left", pad=3)
    panel_label(ax_track, "d", x=-0.07, y=1.04)

    lines = [
        ("rho_triple_concat_cds", "Triple CDS", base.COLORS["teal"], "-"),
        ("rho_HypA_cds", "HypA CDS", base.COLORS["purple"], "-"),
        ("rho_mcrB_cds", "mcrB CDS", base.COLORS["orange"], "-"),
        ("rho_species", "Species tree", base.COLORS["species"], (0, (3, 2))),
    ]
    for col, label, color, linestyle in lines:
        raw = scan[col].astype(float)
        smooth = raw.rolling(window=7, center=True, min_periods=1).mean()
        ax.plot(scan["window_midpoint"], raw, color=color, linewidth=0.35, alpha=0.16, zorder=1)
        ax.plot(scan["window_midpoint"], smooth, color=color, linewidth=1.05 if col != "rho_species" else 0.8,
                linestyle=linestyle, label=label, zorder=3)
    for _, row in parts.iloc[:-1].iterrows():
        ax.axvline(float(row["alignment_end_1based"]), color="#AEB6BB", linewidth=0.55,
                   linestyle=(0, (1.5, 1.7)), zorder=0)

    ax.set_xlim(0, display_end)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Distance-matrix Spearman rho", labelpad=2)
    ax.set_xlabel("Position in component-concatenated alignment (bp)", labelpad=2)
    ax.set_xticks(np.arange(0, 8001, 1000))
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.grid(axis="y", color="#E4E7E9", linewidth=0.45, zorder=0)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.legend(ncol=1, frameon=False, loc="upper left", bbox_to_anchor=(0.835, 0.985),
              handlelength=1.65, labelspacing=0.35, borderaxespad=0.0)
    ax.text(0.005, 0.985, "7-window rolling mean; raw traces shown faintly", transform=ax.transAxes,
            ha="left", va="top", fontsize=3.8, color="#626B70")
    ax.annotate(
        "Triple-HypA interval\ntracks HypA",
        xy=(3600, 0.78),
        xytext=(2300, 0.15),
        ha="center",
        va="center",
        fontsize=4.35,
        color=base.COLORS["purple"],
        arrowprops=dict(arrowstyle="-", color=base.COLORS["purple"], linewidth=0.6),
        bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#B9A8C8", linewidth=0.55),
    )
    ax.annotate(
        "HypA-mcrB interval\nshares HypA topology",
        xy=(5750, 0.78),
        xytext=(5650, 0.16),
        ha="center",
        va="center",
        fontsize=4.35,
        color=base.COLORS["purple"],
        arrowprops=dict(arrowstyle="-", color=base.COLORS["purple"], linewidth=0.6),
        bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#B9A8C8", linewidth=0.55),
    )


def gene_arrow(ax, x0, x1, y, color, label, base, *, height=0.105, fontsize=4.6) -> None:
    poly = Polygon(safe_arrow_polygon(x0, x1, y, height, "+", 0.018), closed=True, facecolor=color,
                   edgecolor="white", linewidth=0.5, zorder=3)
    ax.add_patch(poly)
    if label:
        ax.text((x0 + x1) / 2, y, label, ha="center", va="center", color="white", fontsize=fontsize,
                fontweight="bold", zorder=4)


def status_mark(ax, x, y, supported: bool, base) -> None:
    color = base.COLORS["green"] if supported else base.COLORS["orange_dark"]
    if supported:
        ax.scatter(x, y, s=24, facecolor=color, edgecolor="none", transform=ax.transAxes, zorder=5)
        ax.text(x, y, "+", transform=ax.transAxes, ha="center", va="center", color="white", fontsize=4.2,
                fontweight="bold", zorder=6)
    else:
        ax.plot([x - 0.005, x + 0.005], [y - 0.008, y + 0.008], transform=ax.transAxes, color=color,
                linewidth=1.05, zorder=6, clip_on=False)
        ax.plot([x - 0.005, x + 0.005], [y + 0.008, y - 0.008], transform=ax.transAxes, color=color,
                linewidth=1.05, zorder=6, clip_on=False)


def render_panel_e(ax, source: Path, base) -> None:
    model = pd.read_csv(source / "Figure3e_model_interpretation_source_data_v01.tsv", sep="\t")
    assert (model["status"] == "SUPPORTED").sum() == 1
    assert (model["status"] == "NOT_SUPPORTED").sum() == 3
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Data-supported repeated-recruitment model", loc="left", pad=2)
    panel_label(ax, "e", x=-0.04, y=1.035)

    teal = base.COLORS["teal"]
    purple = base.COLORS["purple"]
    orange = base.COLORS["orange"]
    flank = "#EEE9F3"

    ax.text(0.16, 0.88, "Lineage-native electron-transfer module", ha="center", va="center",
            fontsize=5.2, fontweight="bold")
    gene_arrow(ax, 0.035, 0.115, 0.72, teal, "ET-1", base)
    gene_arrow(ax, 0.120, 0.205, 0.72, teal, "ET-2", base)
    gene_arrow(ax, 0.210, 0.300, 0.72, teal, "ET-3", base)

    donor = FancyBboxPatch((0.385, 0.625), 0.17, 0.20, boxstyle="round,pad=0.018",
                           facecolor="#F7F4F9", edgecolor=purple, linewidth=0.9)
    ax.add_patch(donor)
    ax.text(0.470, 0.725, "Conserved flank\nlinked HypA\nconserved flank", ha="center", va="center",
            fontsize=5.2, color=purple, fontweight="bold", linespacing=1.05)
    ax.annotate("repeated recruitment", xy=(0.470, 0.585), xytext=(0.470, 0.505), ha="center",
                va="center", fontsize=4.8, color=purple, fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color=purple, linewidth=0.9))

    ax.text(0.805, 0.88, "Pre-existing MCRII recipient locus", ha="center", va="center",
            fontsize=5.2, fontweight="bold")
    gene_arrow(ax, 0.635, 0.720, 0.72, orange, "mcrB", base)
    gene_arrow(ax, 0.725, 0.795, 0.72, orange, "mcrD", base)
    gene_arrow(ax, 0.800, 0.870, 0.72, orange, "mcrG", base)
    gene_arrow(ax, 0.875, 0.970, 0.72, orange, "mcrA", base)

    yy = 0.39
    gene_arrow(ax, 0.105, 0.175, yy, teal, "ET-1", base, height=0.095, fontsize=4.2)
    gene_arrow(ax, 0.180, 0.255, yy, teal, "ET-2", base, height=0.095, fontsize=4.2)
    gene_arrow(ax, 0.260, 0.340, yy, teal, "ET-3", base, height=0.095, fontsize=4.2)
    ax.add_patch(Rectangle((0.343, yy - 0.0475), 0.048, 0.095, facecolor=flank,
                           edgecolor="#C6B8D1", linewidth=0.45))
    gene_arrow(ax, 0.392, 0.475, yy, purple, "HypA", base, height=0.095, fontsize=4.2)
    ax.add_patch(Rectangle((0.478, yy - 0.0475), 0.052, 0.095, facecolor=flank,
                           edgecolor="#C6B8D1", linewidth=0.45))
    gene_arrow(ax, 0.533, 0.610, yy, orange, "mcrB", base, height=0.095, fontsize=4.2)
    gene_arrow(ax, 0.615, 0.685, yy, orange, "mcrD", base, height=0.095, fontsize=4.2)
    gene_arrow(ax, 0.690, 0.760, yy, orange, "mcrG", base, height=0.095, fontsize=4.2)
    gene_arrow(ax, 0.765, 0.855, yy, orange, "mcrA", base, height=0.095, fontsize=4.2)
    ax.text(0.480, 0.285, "Repeatedly assembled linked locus", ha="center", va="center",
            fontsize=5.3, fontweight="bold")

    supported = [
        "Linked HypA forms a restricted monophyletic family",
        "Both flanking intervals retain HypA-like histories",
        "Triple and mcrB retain recipient-associated histories",
    ]
    unsupported = [
        "Preassembled four-gene cassette transfer",
        "Whole MCRII-core cotransfer",
        "Target-site duplication or demonstrated transposase insertion",
    ]
    ax.text(0.035, 0.205, "Supported", transform=ax.transAxes, ha="left", va="center", fontsize=5.0,
            fontweight="bold", color=base.COLORS["green"])
    ax.text(0.665, 0.205, "Not supported", transform=ax.transAxes, ha="left", va="center", fontsize=5.0,
            fontweight="bold", color=base.COLORS["orange_dark"])
    yvals = [0.145, 0.095, 0.045]
    for yv, text in zip(yvals, supported):
        status_mark(ax, 0.040, yv, True, base)
        ax.text(0.053, yv, text, transform=ax.transAxes, ha="left", va="center", fontsize=4.25)
    for yv, text in zip(yvals, unsupported):
        status_mark(ax, 0.668, yv, False, base)
        ax.text(0.680, yv, text, transform=ax.transAxes, ha="left", va="center", fontsize=4.25)


def save_panel_assets(source: Path, base, out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []

    figures = {}
    fig_a, ax_a = plt.subplots(figsize=(3.05, 2.30))
    fig_a.subplots_adjust(left=0.055, right=0.985, top=0.93, bottom=0.025)
    render_panel_a(ax_a, source, base)
    figures["a"] = fig_a

    fig_b, ax_b = plt.subplots(figsize=(4.80, 2.30))
    fig_b.subplots_adjust(left=0.06, right=0.985, top=0.93, bottom=0.17)
    render_panel_b(ax_b, source, base)
    figures["b"] = fig_b

    fig_c, ax_c = plt.subplots(figsize=(3.05, 2.05))
    fig_c.subplots_adjust(left=0.055, right=0.985, top=0.92, bottom=0.025)
    render_panel_c(ax_c, source, base)
    figures["c"] = fig_c

    fig_d = plt.figure(figsize=(5.20, 2.15))
    gs_d = fig_d.add_gridspec(2, 1, height_ratios=[0.24, 0.76], left=0.075, right=0.985,
                              top=0.93, bottom=0.18, hspace=0.015)
    ax_dt = fig_d.add_subplot(gs_d[0, 0])
    ax_d = fig_d.add_subplot(gs_d[1, 0])
    render_panel_d(ax_dt, ax_d, source, base)
    figures["d"] = fig_d

    fig_e, ax_e = plt.subplots(figsize=(7.40, 1.55))
    fig_e.subplots_adjust(left=0.03, right=0.99, top=0.86, bottom=0.035)
    render_panel_e(ax_e, source, base)
    figures["e"] = fig_e

    for label, fig in figures.items():
        stem = out_dir / f"Figure3_panel_{label}_{VERSION}"
        for suffix, kwargs in [
            (".pdf", {}),
            (".svg", {}),
            (".png", {"dpi": 600}),
        ]:
            path = stem.with_suffix(suffix)
            fig.savefig(path, bbox_inches="tight", pad_inches=0.025, facecolor="white", **kwargs)
            paths.append(path)
        plt.close(fig)
    return paths


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate_sources(source: Path) -> list[dict[str, str]]:
    trait = pd.read_csv(source / "Figure3a_MCRII_cluster_trait_source_data_v02.tsv", sep="\t")
    loci = pd.read_csv(source / "Figure3b_MCRII_15_locus_summary_v02.tsv", sep="\t")
    genes = pd.read_csv(source / "Figure3b_MCRII_15_synteny_source_data_v02.tsv", sep="\t")
    family = pd.read_csv(source / "Figure3c_HypA_family_summary_v01.tsv", sep="\t").set_index("metric")["value"]
    scan = pd.read_csv(source / "Figure3d_sliding_window_ancestry_source_data_v01.tsv", sep="\t")
    parts = pd.read_csv(source / "Figure3d_component_partitions_v01.tsv", sep="\t")
    model = pd.read_csv(source / "Figure3e_model_interpretation_source_data_v01.tsv", sep="\t")

    corrected = {}
    for cluster in ["CL0002", "CL0029"]:
        block = genes[genes["ANI_cluster_id"].astype(str).str.endswith(cluster)]
        corrected[cluster] = sorted(block.loc[block["gene_label"].isin(["mcrD", "mcrG"]), "gene_label"].tolist())

    checks = [
        ("panel_a_cluster_count", len(trait), 17),
        ("panel_a_linked_count", int(trait["linked_HypA_present"].map(as_bool).sum()), 8),
        ("panel_a_complete_count", int(trait["complete_MCRII_locus"].map(as_bool).sum()), 15),
        ("panel_b_locus_count", len(loci), 15),
        ("panel_b_linked_count", int(loci["linked_HypA_present"].map(as_bool).sum()), 8),
        ("panel_b_fusion_flag_count", int(loci["has_mcrDG_fusion_bool"].map(as_bool).sum()), 0),
        ("panel_b_fusion_gene_class_count", int(genes["gene_class"].eq("mcrDG_fusion").sum()), 0),
        ("CL0002_separate_mcrD_mcrG", ",".join(corrected["CL0002"]), "mcrD,mcrG"),
        ("CL0029_separate_mcrD_mcrG", ",".join(corrected["CL0029"]), "mcrD,mcrG"),
        ("panel_c_linked_haplotype_count", int(family["linked_haplotypes"]), 7),
        ("panel_c_linked_clade_support", f"{int(family['linked_clade_SH_aLRT'])}/{int(family['linked_clade_UFBoot'])}", "100/100"),
        ("panel_d_window_count", len(scan), 157),
        ("panel_d_alignment_end", int(parts["alignment_end_1based"].max()), 8142),
        ("panel_e_supported_model_count", int(model["status"].eq("SUPPORTED").sum()), 1),
        ("panel_e_not_supported_model_count", int(model["status"].eq("NOT_SUPPORTED").sum()), 3),
    ]
    rows = []
    for name, observed, expected in checks:
        status = "PASS" if str(observed) == str(expected) else "FAIL"
        rows.append({"check": name, "observed": str(observed), "expected": str(expected), "status": status})
    failures = [row for row in rows if row["status"] != "PASS"]
    if failures:
        raise AssertionError(f"Figure 3 source validation failed: {failures}")
    return rows


def write_release_records(bundle: Path, main_paths: list[Path], panel_paths: list[Path], source_checks: list[dict[str, str]]) -> None:
    qa_dir = bundle / "QA"
    provenance = bundle / "provenance"
    qa_dir.mkdir(parents=True, exist_ok=True)
    provenance.mkdir(parents=True, exist_ok=True)

    svg_text = main_paths[1].read_text(encoding="utf-8")
    png = plt.imread(main_paths[2])
    final_checks = list(source_checks)
    final_checks.extend(
        [
            {"check": "main_output_format_count", "observed": str(len(main_paths)), "expected": "4", "status": "PASS" if len(main_paths) == 4 else "FAIL"},
            {"check": "single_panel_asset_count", "observed": str(len(panel_paths)), "expected": "15", "status": "PASS" if len(panel_paths) == 15 else "FAIL"},
            {"check": "prohibited_fusion_label_absent", "observed": str("mcrDG fusion" not in svg_text), "expected": "True", "status": "PASS" if "mcrDG fusion" not in svg_text else "FAIL"},
            {"check": "main_png_width_px", "observed": str(png.shape[1]), "expected": ">=4000", "status": "PASS" if png.shape[1] >= 4000 else "FAIL"},
            {"check": "main_png_height_px", "observed": str(png.shape[0]), "expected": ">=3000", "status": "PASS" if png.shape[0] >= 3000 else "FAIL"},
        ]
    )
    if any(row["status"] != "PASS" for row in final_checks):
        raise AssertionError("Figure 3 post-render validation failed")
    qa_path = qa_dir / "Figure3_v03_editorial_data_and_render_QA.tsv"
    pd.DataFrame(final_checks).to_csv(qa_path, sep="\t", index=False)

    relevant_sources = [
        source_path
        for source_path in sorted((bundle / "source_data").iterdir())
        if source_path.is_file() and source_path.name.startswith("Figure3")
    ]
    script_path = Path(__file__).resolve()
    manifest_files = relevant_sources + [script_path, qa_path] + main_paths + panel_paths
    manifest = []
    for path in manifest_files:
        manifest.append(
            {
                "role": "source_data" if path.parent == bundle / "source_data" else "artifact",
                "relative_path": str(path.relative_to(bundle)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    pd.DataFrame(manifest).to_csv(
        provenance / "Figure3_v03_editorial_artifact_manifest.tsv", sep="\t", index=False
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Render editorially refined, REP04-corrected Figure 3.")
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    bundle = args.project_dir.resolve()
    source = bundle / "source_data"
    outputs = bundle / "outputs"
    panels = outputs / "panels_v03_editorial"
    outputs.mkdir(parents=True, exist_ok=True)
    panels.mkdir(parents=True, exist_ok=True)

    base = load_v01_renderer(bundle / "scripts/311_render_Figure3_HypA_recruitment_v01.py")
    refine_style()
    source_checks = validate_sources(source)

    fig = plt.figure(figsize=(7.50, 5.55), constrained_layout=False)
    gs = fig.add_gridspec(
        3,
        2,
        width_ratios=[0.84, 1.42],
        height_ratios=[1.52, 1.11, 0.93],
        left=0.050,
        right=0.965,
        top=0.966,
        bottom=0.045,
        hspace=0.31,
        wspace=0.16,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    dgs = gs[1, 1].subgridspec(2, 1, height_ratios=[0.24, 0.76], hspace=0.015)
    ax_dt = fig.add_subplot(dgs[0, 0])
    ax_d = fig.add_subplot(dgs[1, 0])
    ax_e = fig.add_subplot(gs[2, :])

    render_panel_a(ax_a, source, base)
    render_panel_b(ax_b, source, base)
    render_panel_c(ax_c, source, base)
    render_panel_d(ax_dt, ax_d, source, base)
    render_panel_e(ax_e, source, base)

    main_paths = [
        outputs / f"{STEM}.pdf",
        outputs / f"{STEM}.svg",
        outputs / f"{STEM}.png",
        outputs / f"{STEM}_preview.png",
    ]
    fig.savefig(main_paths[0], facecolor="white")
    fig.savefig(main_paths[1], facecolor="white")
    fig.savefig(main_paths[2], dpi=600, facecolor="white")
    fig.savefig(main_paths[3], dpi=200, facecolor="white")
    panel_paths = save_panel_assets(source, base, panels)
    plt.close(fig)
    write_release_records(bundle, main_paths, panel_paths, source_checks)


if __name__ == "__main__":
    main()
