#!/usr/bin/env python3
"""Render phylogeny-aware MCRII candidate diagnostics and full presence matrix."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.patches import Patch, Rectangle
from statsmodels.stats.proportion import confint_proportions_2indep

from figure2_supp_style_v01 import COL, clean_axis, panel_label, setup_style

PACKAGE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd().resolve()
SRC = PACKAGE / "04_source_data" / "FigureS1_S2"
OUT = PACKAGE / "01_submission_ready"
OUT.mkdir(parents=True, exist_ok=True)
setup_style(6.8)

cand = pd.read_csv(SRC / "Figure2_supp_MCRII_candidate_family_statistics_v01.tsv", sep="\t").sort_values("display_order")
clusters = pd.read_csv(SRC / "Figure2_supp_MCRII_cluster_annotations_v01.tsv", sep="\t").sort_values("tree_order")
pres = pd.read_csv(SRC / "Figure2_supp_MCRII_candidate_presence_long_v01.tsv", sep="\t")
diag = pd.read_csv(SRC / "Figure2_supp_contrast_phylogenetic_diagnostics_v01.tsv", sep="\t")
pairs = pd.read_csv(SRC / "Figure2_supp_phylogenetic_matched_pairs_v01.tsv", sep="\t")
tree = Phylo.read(SRC / "Figure2_supp_MCRII_comparison_tree_76clusters_v01.treefile", "newick")

contrast_short = {
    "MCRII_PRESENT_vs_MCRI_ONLY": "MCRII+",
    "DUAL_vs_MCRI_ONLY": "Dual MCRI+MCRII",
    "MCRII_ONLY_vs_MCRI_ONLY": "MCRII-only",
    "C452A_vs_CANONICAL_MCRII": "C452A",
    # The original composite-ORF call was a translation-table artefact.
    "MCRDG_FUSION_vs_OTHER_MCRII": "Dual-background",
}

fig = plt.figure(figsize=(183 / 25.4, 252 / 25.4))
outer = fig.add_gridspec(
    2, 1, height_ratios=[0.76, 1.62], left=0.092, right=0.99, bottom=0.065, top=0.97, hspace=0.28
)
top = outer[0].subgridspec(1, 3, width_ratios=[0.92, 1.00, 1.65], wspace=0.48)
ax_a = fig.add_subplot(top[0, 0])
ax_b = fig.add_subplot(top[0, 1])
ax_c = fig.add_subplot(top[0, 2])

# a: formal contrast diagnostics.
formal = diag[diag.formal_inference.astype(bool)].copy()
formal["label"] = formal.contrast_id.map(contrast_short)
formal.loc[formal.contrast_id == "DUAL_vs_MCRI_ONLY", "label"] = "Dual\nMCRI+MCRII"
formal = formal.set_index("contrast_id").loc[
    ["MCRII_PRESENT_vs_MCRI_ONLY", "DUAL_vs_MCRI_ONLY", "MCRII_ONLY_vs_MCRI_ONLY"]
].reset_index()
y = np.arange(len(formal))[::-1]
for yi, (_, row) in zip(y, formal.iterrows()):
    size = 20 + 7.5 * row.null_effective_information
    ax_a.scatter(row.null_phylogeny_covariate_AUC, yi, s=size, color=COL["blue"], alpha=0.80,
                 edgecolor="white", linewidth=0.6)
    ax_a.text(1.005, yi, f"{int(row.case_clusters)}/{int(row.control_clusters)}",
              va="center", ha="left", fontsize=5.7)
    ax_a.text(0.505, yi - 0.28, f"Fitch P={row.phylogenetic_clustering_lower_tail_p:.3f}",
              va="center", ha="left", fontsize=5.2, color=COL["mid"])
ax_a.axvline(0.5, color=COL["light"], linewidth=0.8, linestyle="--")
ax_a.set_yticks(y)
ax_a.set_yticklabels(formal["label"])
ax_a.set_xlim(0.48, 1.08)
ax_a.set_ylim(-0.65, 2.55)
ax_a.set_xticks([0.5, 0.7, 0.9])
ax_a.set_xlabel("Phylogeny-only null AUC")
ax_a.set_title("Formal contrast identifiability", loc="left", pad=5)
ax_a.text(1.005, 2.43, "case/control", fontsize=5.3, color=COL["mid"], ha="left", va="bottom")
clean_axis(ax_a)
panel_label(ax_a, "a")

# b: matched-pair distances.
contrast_order = [
    "MCRII_PRESENT_vs_MCRI_ONLY", "DUAL_vs_MCRI_ONLY", "MCRII_ONLY_vs_MCRI_ONLY",
    "C452A_vs_CANONICAL_MCRII", "MCRDG_FUSION_vs_OTHER_MCRII",
]
rng = np.random.default_rng(20260731)
for i, contrast in enumerate(contrast_order):
    sub = pairs[pairs.contrast_id == contrast].copy()
    formal_flag = bool(diag.loc[diag.contrast_id == contrast, "formal_inference"].iloc[0])
    base_color = COL["blue"] if formal_flag else COL["mid"]
    jitter = rng.uniform(-0.12, 0.12, len(sub))
    for xj, (_, row) in zip(i + jitter, sub.iterrows()):
        ax_b.scatter(xj, row.patristic_distance, s=15,
                     facecolor=base_color if bool(row.same_GTDB_species) else "white",
                     edgecolor=base_color, linewidth=0.7, alpha=0.90)
    med = sub.patristic_distance.median()
    ax_b.hlines(med, i - 0.22, i + 0.22, color=COL["dark"], linewidth=1.2)
ax_b.set_yscale("log")
ax_b.set_ylim(5e-4, 0.13)
ax_b.set_yticks([0.001, 0.01, 0.1])
ax_b.get_yaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%.3g"))
ax_b.set_xticks(range(len(contrast_order)))
ax_b.set_xticklabels([contrast_short[x] for x in contrast_order], rotation=38, ha="right")
ax_b.set_ylabel("Patristic distance")
ax_b.set_title("Phylogenetic matched-pair proximity", loc="left", pad=5, fontsize=7.2)
legend = [
    mpl.lines.Line2D([0], [0], marker="o", linestyle="", markerfacecolor=COL["blue"], markeredgecolor=COL["blue"], label="Same GTDB species", markersize=4),
    mpl.lines.Line2D([0], [0], marker="o", linestyle="", markerfacecolor="white", markeredgecolor=COL["blue"], label="Different species", markersize=4),
]
ax_b.legend(handles=legend, frameon=False, loc="upper right", handletextpad=0.3)
clean_axis(ax_b)
panel_label(ax_b, "b")

# c: family-level effect sizes and phylogenetic q values.
cand_plot = cand.sort_values("display_order", ascending=False).copy()
yc = np.arange(len(cand_plot))
for yi, (_, row) in zip(yc, cand_plot.iterrows()):
    lo, hi = confint_proportions_2indep(
        int(row.case_present), int(row.case_clusters), int(row.control_present), int(row.control_clusters),
        method="newcomb", compare="diff"
    )
    color = COL["teal"] if row.tier_label == "Tier 1" else COL["orange"]
    ax_c.hlines(yi, lo, hi, color=color, linewidth=0.9)
    marker = "D" if bool(row.repeated_MCRII_neighborhood_linkage) else "o"
    ax_c.scatter(row.prevalence_difference, yi, s=22 if marker == "D" else 18, marker=marker,
                 color=color, edgecolor="white", linewidth=0.45, zorder=3)
    q = row.phylo_weighted_bootstrap_q_BH
    ax_c.text(0.735, yi, f"{q:.3f}", ha="left", va="center", fontsize=5.25, color=COL["mid"])
ax_c.axvline(0, color=COL["light"], linewidth=0.8)
ax_c.axvline(0.5, color=COL["pale"], linewidth=0.7)
ax_c.set_yticks(yc)
effect_label = {
    "OG0001480": "OG1480  Hmd",
    "OG0001484": "OG1484  HcgC",
    "OG0001508": "OG1508  FeGP synthase",
    "OG0001522": "OG1522  GP adenylase",
    "OG0001523": "OG1523  HcgG",
    "OG0002163": "OG2163  ClpC",
    "OG0002312": "OG2312  Csm3",
    "OG0002343": "OG2343  Csm4",
    "OG0002344": "OG2344  Csm1/Cas10",
    "OG0002376": "OG2376  Csm2",
    "OG0002490": "OG2490  Cas6b-like",
    "OG0002535": "OG2535  HypA-like",
    "OG0001739": "OG1739  sulfurtransferase",
    "OG0002205": "OG2205  BrxZ/PglZ",
    "OG0002543": "OG2543  DUF4314",
}
ax_c.set_yticklabels([effect_label[r.family_id] for _, r in cand_plot.iterrows()], fontsize=4.9)
ax_c.set_xlim(-0.08, 0.83)
ax_c.set_ylim(-0.8, len(cand_plot) - 0.2)
ax_c.set_xticks([0, 0.25, 0.50, 0.75])
ax_c.set_xticklabels(["0", "25", "50", "75"])
ax_c.set_xlabel("MCRII+ minus MCRI-only prevalence (percentage points)")
ax_c.set_title("Candidate effect sizes and phylogenetic FDR", loc="left", pad=5, fontsize=7.2)
ax_c.text(0.735, len(cand_plot) - 0.25, "q_phylo", ha="left", va="bottom", fontsize=5.3, color=COL["mid"])
handles = [
    mpl.lines.Line2D([0], [0], marker="o", linestyle="", color=COL["teal"], label="Tier 1", markersize=4),
    mpl.lines.Line2D([0], [0], marker="o", linestyle="", color=COL["orange"], label="Tier 2", markersize=4),
    mpl.lines.Line2D([0], [0], marker="D", linestyle="", color=COL["teal"], label="Repeated MCRII linkage", markersize=4),
]
ax_c.legend(handles=handles, frameon=False, loc="upper left", bbox_to_anchor=(0.0, -0.13),
            ncol=3, handletextpad=0.3, columnspacing=0.75)
clean_axis(ax_c)
panel_label(ax_c, "c", x=-0.07)

# d: species-tree ordered candidate presence matrix.
bottom = outer[1].subgridspec(1, 6, width_ratios=[1.15, 0.62, 0.11, 0.11, 0.11, 2.25], wspace=0.025)
ax_tree = fig.add_subplot(bottom[0, 0])
ax_lab = fig.add_subplot(bottom[0, 1])
ax_sp = fig.add_subplot(bottom[0, 2])
ax_state = fig.add_subplot(bottom[0, 3])
ax_q = fig.add_subplot(bottom[0, 4])
ax_hm = fig.add_subplot(bottom[0, 5])

terminals = tree.get_terminals()
name_to_y = {t.name: i for i, t in enumerate(terminals)}
depths = tree.depths()
if max(depths.values()) == 0:
    depths = tree.depths(unit_branch_lengths=True)

def clade_y(clade):
    if clade.is_terminal():
        return name_to_y[clade.name]
    ys = [clade_y(c) for c in clade.clades]
    return (min(ys) + max(ys)) / 2.0

def draw_clade(clade):
    x = depths[clade]
    if clade.clades:
        child_ys = [clade_y(c) for c in clade.clades]
        ax_tree.plot([x, x], [min(child_ys), max(child_ys)], color=COL["dark"], linewidth=0.35)
        for child in clade.clades:
            yc2 = clade_y(child)
            ax_tree.plot([x, depths[child]], [yc2, yc2], color=COL["dark"], linewidth=0.35)
            draw_clade(child)

draw_clade(tree.root)
n = len(terminals)
for ax in [ax_tree, ax_lab, ax_sp, ax_state, ax_q, ax_hm]:
    ax.set_ylim(n - 0.5, -0.5)

ax_tree.set_xlim(-0.005, max(depths.values()) * 1.02)
ax_tree.axis("off")
ax_tree.set_title("Species tree", fontsize=5.8, pad=5)
panel_label(ax_tree, "d", x=-0.13, y=1.03)

cluster_order = [t.name for t in terminals]
clu = clusters.set_index("cluster_id").loc[cluster_order].reset_index()
ax_lab.set_xlim(0, 1)
ax_lab.set_xticks([])
ax_lab.set_yticks(range(n))
ax_lab.set_yticklabels(clu.cluster_short_label, fontsize=3.15)
ax_lab.tick_params(axis="y", length=0, pad=1)
for s in ax_lab.spines.values(): s.set_visible(False)
ax_lab.set_title("ANI cluster", fontsize=5.8, pad=5)

species_order = ["M. sp900314635", "M. sp902784195", "Other named species", "Unassigned species"]
species_colors = {
    "M. sp900314635": "#A7BAC5",
    "M. sp902784195": "#D7A06E",
    "Other named species": "#8DB29A",
    "Unassigned species": "#D7DADD",
}
state_order = ["MCRI-only", "Dual MCRI+MCRII", "MCRII-only"]
state_colors = {"MCRI-only": "#E8EBED", "Dual MCRI+MCRII": COL["teal"], "MCRII-only": COL["orange"]}
quality_order = ["Below MQ", "MQ", "HQ"]
quality_colors = {"Below MQ": COL["belowmq"], "MQ": COL["mq"], "HQ": COL["hq"]}

def strip(ax, values, color_map, title):
    for i, value in enumerate(values):
        ax.add_patch(Rectangle((-0.5, i - 0.5), 1, 1, facecolor=color_map[value], edgecolor="white", linewidth=0.15))
    ax.set_xlim(-0.5, 0.5)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title(title, fontsize=5.4, pad=5)

strip(ax_sp, clu.species_group.tolist(), species_colors, "Sp.")
strip(ax_state, clu.MCR_state_label.tolist(), state_colors, "MCR")
strip(ax_q, clu.quality_label.tolist(), quality_colors, "Q")

fam_order = cand.family_id.tolist()
mat = pres.pivot(index="cluster_id", columns="family_id", values="present").loc[cluster_order, fam_order].to_numpy()
ax_hm.set_xlim(-0.5, len(fam_order) - 0.5)
for i in range(n):
    for j, fid in enumerate(fam_order):
        ax_hm.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="white", edgecolor=COL["pale"], linewidth=0.18))
        if mat[i, j] > 0:
            row = cand[cand.family_id == fid].iloc[0]
            color = COL["teal"] if row.tier_label == "Tier 1" else COL["orange"]
            ax_hm.add_patch(Rectangle((j - 0.42, i - 0.42), 0.84, 0.84, facecolor=color, edgecolor="none"))
# Highlight HypA-linked column without obscuring presence.
hypa_j = fam_order.index("OG0002535")
ax_hm.add_patch(Rectangle((hypa_j - 0.5, -0.5), 1, n, fill=False, edgecolor=COL["dark"], linewidth=0.75))
for boundary in [4.5, 5.5, 10.5, 11.5]:
    ax_hm.axvline(boundary, color=COL["mid"], linewidth=0.55)
ax_hm.set_yticks([])
ax_hm.set_xticks(range(len(fam_order)))
compact_label = {
    "OG0001480": "Hmd/1480",
    "OG0001484": "HcgC/1484",
    "OG0001508": "FeGP synth/1508",
    "OG0001522": "GP adeny./1522",
    "OG0001523": "HcgG/1523",
    "OG0002163": "ClpC/2163",
    "OG0002312": "Csm3/2312",
    "OG0002343": "Csm4/2343",
    "OG0002344": "Csm1/2344",
    "OG0002376": "Csm2/2376",
    "OG0002490": "Cas6b/2490",
    "OG0002535": "HypA/2535",
    "OG0001739": "Sft/1739",
    "OG0002205": "BrxZ/2205",
    "OG0002543": "DUF4314/2543",
}
xt = [compact_label[fid] for fid in fam_order]
ax_hm.set_xticklabels(xt, rotation=90, ha="center", va="bottom", fontsize=4.0)
for tick, (_, row) in zip(ax_hm.get_xticklabels(), cand.iterrows()):
    tick.set_color(COL["teal"] if row.tier_label == "Tier 1" else COL["orange"])
ax_hm.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, length=0, pad=2)
for s in ax_hm.spines.values(): s.set_visible(False)
ax_hm.set_title("Candidate-family presence", fontsize=5.8, pad=5)
# Explicit cluster labels after all annotation-axis formatting.
ax_lab.set_yticks(range(n))
ax_lab.set_yticklabels(clu.cluster_short_label, fontsize=3.15)
ax_lab.tick_params(axis="y", length=0, pad=1)

legend_handles = (
    [Patch(facecolor=species_colors[x], edgecolor="none", label=x) for x in species_order]
    + [Patch(facecolor=state_colors[x], edgecolor="none", label=x) for x in state_order]
    + [Patch(facecolor=quality_colors[x], edgecolor="none", label=x) for x in quality_order]
)
fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.53, 0.005), ncol=5,
           frameon=False, columnspacing=0.85, handlelength=1.0, handletextpad=0.3, fontsize=5.0)

base = OUT / "SupplementaryFigureS2_MCRII_association_diagnostics_v05"
fig.savefig(base.with_suffix(".pdf"), dpi=600)
fig.savefig(base.with_suffix(".svg"), dpi=600)
fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUT / "SupplementaryFigureS2_MCRII_association_diagnostics_v05_preview.png", dpi=220, facecolor="white")
plt.close(fig)
