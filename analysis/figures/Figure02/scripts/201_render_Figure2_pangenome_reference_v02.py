#!/usr/bin/env python3
"""Reference renderer for Figure 2 v02."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from statsmodels.nonparametric.smoothers_lowess import lowess

PACKAGE_DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd().resolve()
SRC = PACKAGE_DIR / "source_data"
OUT = PACKAGE_DIR / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Arimo", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7.0,
    "axes.titlesize": 8.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.1,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "legend.fontsize": 6.1,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

COL = {
    "blue": "#2F5D7C",
    "orange": "#D38445",
    "teal": "#3B7F78",
    "green": "#6B9A78",
    "dark": "#222222",
    "mid": "#6F7478",
    "light": "#D7DADD",
    "pale": "#EEF0F1",
    "tierC": "#DCE7DF",
    "tierB": "#AFC9C0",
    "tierA": "#5D8E86",
}


def clean_axis(ax, keep_left=True, keep_bottom=True):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(keep_left)
    ax.spines["bottom"].set_visible(keep_bottom)
    ax.tick_params(direction="out", pad=2)


def panel_label(ax, letter):
    ax.text(-0.09, 1.05, letter, transform=ax.transAxes, fontsize=9.0,
            fontweight="bold", va="top", ha="left")


a_curve = pd.read_csv(SRC / "Figure2a_open_pangenome_curve_v02.tsv", sep="\t")
a_heaps = pd.read_csv(SRC / "Figure2a_heaps_summary_v02.tsv", sep="\t")
b_audit = pd.read_csv(SRC / "Figure2b_family_universe_audit_v02.tsv", sep="\t")
b_freq = pd.read_csv(SRC / "Figure2b_quality_aware_frequency_spectrum_v02.tsv", sep="\t")
c = pd.read_csv(SRC / "Figure2c_completeness_family_richness_v02.tsv", sep="\t")
c_corr = pd.read_csv(SRC / "Figure2c_correlation_summary_v02.tsv", sep="\t").iloc[0]
c_tier = pd.read_csv(SRC / "Figure2c_quality_tier_summary_v02.tsv", sep="\t")
e = pd.read_csv(SRC / "Figure2e_MCRII_accessory_modules_v02.tsv", sep="\t").sort_values("display_order")

fig = plt.figure(figsize=(183 / 25.4, 170 / 25.4), constrained_layout=False)
gs = fig.add_gridspec(
    2, 3,
    width_ratios=[1.24, 1.05, 1.08],
    height_ratios=[1.00, 1.12],
    left=0.065, right=0.988, bottom=0.075, top=0.968,
    wspace=0.39, hspace=0.56,
)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[0, 2])
ax_d = fig.add_subplot(gs[1, 0])
ax_e = fig.add_subplot(gs[1, 1:])

# a: open pangenome
cohort_style = {
    "R146_ALL_MEMBER_CLUSTER": (COL["blue"], "All 146 ANI clusters"),
    "R85_HQMQ_CLUSTER": (COL["orange"], "HQ/MQ-supported clusters (n=85)"),
}
for cohort_id, (color, label) in cohort_style.items():
    sub = a_curve[a_curve.cohort_id == cohort_id]
    x = sub.sampled_units.to_numpy()
    ax_a.fill_between(x, sub.cumulative_families_q025.to_numpy(), sub.cumulative_families_q975.to_numpy(),
                      color=color, alpha=0.13, linewidth=0)
    ax_a.plot(x, sub.cumulative_families_mean.to_numpy(), color=color, linewidth=1.25, label=label)
primary = a_heaps[a_heaps.cohort_id == "R146_ALL_MEMBER_CLUSTER"].iloc[0]
ax_a.set_title("Open pangenome across ANI clusters", loc="left", pad=5)
ax_a.text(
    0.01, 0.94,
    "Heaps' " + r"$\gamma$" + f" = {primary.heaps_gamma_median:.3f} "
    f"({primary.heaps_gamma_q025:.3f}-{primary.heaps_gamma_q975:.3f})\n"
    f"{primary.mean_families_added_by_final_unit:.1f} families added at cluster 146",
    transform=ax_a.transAxes, va="top", ha="left", fontsize=6.5, color=COL["dark"],
)
ax_a.set_xlabel("ANI99/AF50 clusters sampled")
ax_a.set_ylabel("Cumulative QC families")
ax_a.set_xlim(0, 150)
ax_a.set_ylim(500, 7300)
ax_a.set_xticks([0, 25, 50, 75, 100, 125, 150])
ax_a.set_yticks([1000, 3000, 5000, 7000])
ax_a.legend(loc="lower right", frameon=False, handlelength=2.4, borderaxespad=0.2)
clean_axis(ax_a)
panel_label(ax_a, "a")

# b: frequency spectrum after quality control
agg = (
    b_freq.groupby(["cohort_id", "display_stratum", "display_order"], as_index=False)
    .agg(family_count=("family_count", "sum"))
    .sort_values(["cohort_id", "display_order"])
)
strata_order = [
    ">=90% prevalence", "Shell (15-<90%)", "Cloud (2-<15%)",
    "Rare/singleton (<2%)", "Not detected",
]
strata_colors = {
    ">=90% prevalence": COL["blue"],
    "Shell (15-<90%)": COL["teal"],
    "Cloud (2-<15%)": "#91A9B4",
    "Rare/singleton (<2%)": COL["orange"],
    "Not detected": COL["light"],
}
bar_y = {"R146_ALL_MEMBER_CLUSTER": 1.0, "R85_HQMQ_CLUSTER": 0.25}
bar_label = {"R146_ALL_MEMBER_CLUSTER": "All 146 clusters", "R85_HQMQ_CLUSTER": "HQ/MQ-supported\nclusters (n=85)"}
for cohort_id, y in bar_y.items():
    left = 0
    sub = agg[agg.cohort_id == cohort_id]
    for stratum in strata_order:
        row = sub[sub.display_stratum == stratum]
        value = int(row.family_count.iloc[0]) if not row.empty else 0
        ax_b.barh(y, value, left=left, height=0.42, color=strata_colors[stratum], edgecolor="white", linewidth=0.35)
        if value >= 700:
            text_color = "white" if stratum in [">=90% prevalence", "Shell (15-<90%)", "Rare/singleton (<2%)"] else COL["dark"]
            ax_b.text(left + value / 2, y, f"{value:,}", ha="center", va="center", fontsize=5.7, color=text_color)
        left += value
    ax_b.text(-180, y, bar_label[cohort_id], ha="right", va="center", fontsize=6.1)
complete = int(b_audit.denominator.iloc[0])
assigned = int(b_audit.loc[b_audit.category == "Assigned orthogroups", "family_count"].iloc[0])
unassigned = int(b_audit.loc[b_audit.category == "Unassigned singleton families", "family_count"].iloc[0])
qc = int(b_audit.loc[b_audit.category.str.startswith("Assigned, non-short"), "family_count"].iloc[0])
ax_b.set_title("Quality-aware family-frequency spectrum", loc="left", pad=5)
ax_b.text(
    0.0, 1.00,
    f"{complete:,} total = {assigned:,} assigned + {unassigned:,} unassigned singletons\n"
    f"{qc:,} assigned, non-short-dominated families shown",
    transform=ax_b.transAxes, va="top", ha="left", fontsize=6.0, color=COL["dark"],
)
ax_b.set_xlim(0, 7000)
ax_b.set_ylim(-0.22, 1.75)
ax_b.set_xlabel("Families")
ax_b.set_yticks([])
ax_b.set_xticks([0, 2000, 4000, 6000])
handles = [mpl.patches.Patch(facecolor=strata_colors[s], edgecolor="none", label=s) for s in strata_order]
ax_b.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.50, -0.43), ncol=2,
            frameon=False, columnspacing=0.9, handlelength=1.2, handletextpad=0.35)
clean_axis(ax_b, keep_left=False)
panel_label(ax_b, "b")

# c: completeness and observed richness
quality_order = ["Below MQ", "MQ", "HQ"]
quality_colors = {"Below MQ": "#8EA7B8", "MQ": COL["orange"], "HQ": COL["green"]}
for q in quality_order:
    sub = c[c.quality_label == q]
    ax_c.scatter(sub.checkm2_completeness, sub.families_present, s=7.5, alpha=0.58,
                 color=quality_colors[q], linewidths=0, label=q)
sm = lowess(c.families_present.to_numpy(), c.checkm2_completeness.to_numpy(), frac=0.36, it=1, return_sorted=True)
ax_c.plot(sm[:, 0], sm[:, 1], color=COL["dark"], linewidth=1.0)
for _, row in c_tier.iterrows():
    ax_c.scatter(row.completeness_median, row.families_present_median, s=30, marker="D",
                 color=quality_colors[row.quality_label], edgecolor="white", linewidth=0.65, zorder=5)
ax_c.set_title("Completeness and family richness", loc="left", pad=5, fontsize=7.8)
ax_c.text(0.01, 0.95, r"Spearman $\rho$" + f" = {c_corr.Spearman_rho:.3f}; P = 3.3 x 10^-186",
          transform=ax_c.transAxes, va="top", ha="left", fontsize=6.5)
ax_c.set_xlabel("CheckM2 completeness (%)")
ax_c.set_ylabel("Families detected per genome")
ax_c.set_xlim(24, 102)
ax_c.set_ylim(300, 2225)
ax_c.set_xticks([30, 50, 70, 90])
ax_c.set_yticks([500, 1000, 1500, 2000])
ax_c.legend(loc="lower right", frameon=False, handletextpad=0.3, borderaxespad=0.2)
clean_axis(ax_c)
panel_label(ax_c, "c")

# d: nested persistent sets
ax_d.set_title("Nested persistent-family evidence tiers", loc="left", pad=5)
ax_d.set_xlim(0, 1)
ax_d.set_ylim(0, 1)
ax_d.axis("off")
boxes = [
    (0.02, 0.08, 0.96, 0.78, COL["tierC"], "Tier C", 1147, "model-dependent sensitivity"),
    (0.13, 0.22, 0.74, 0.50, COL["tierB"], "Tier B", 683, "preferred persistent set"),
    (0.28, 0.38, 0.44, 0.18, COL["tierA"], "Tier A", 248, "conservative observed"),
]
for x, y, w, h, color, name, count, desc in boxes:
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.018",
                           linewidth=0.65, edgecolor="white", facecolor=color)
    ax_d.add_patch(patch)
    if name == "Tier C":
        ax_d.text(x + 0.03, y + h - 0.08, f"{name}  {count:,}", fontweight="bold", va="top", fontsize=7.1)
        ax_d.text(x + 0.03, y + h - 0.17, desc, va="top", fontsize=6.0, color=COL["mid"])
    elif name == "Tier B":
        ax_d.text(x + 0.03, y + h - 0.08, f"{name}  {count:,}", fontweight="bold", va="top", fontsize=7.1)
        ax_d.text(x + 0.03, y + h - 0.17, desc, va="top", fontsize=6.0, color=COL["dark"])
    else:
        ax_d.text(x + w / 2, y + h / 2 + 0.03, f"{name}  {count:,}", fontweight="bold", ha="center", va="center", fontsize=7.1, color="white")
        ax_d.text(x + w / 2, y + h / 2 - 0.045, desc, ha="center", va="center", fontsize=5.6, color="white")
sc = FancyBboxPatch((0.47, 0.255), 0.31, 0.095, boxstyle="round,pad=0.006,rounding_size=0.015",
                    linewidth=0.7, edgecolor=COL["dark"], facecolor="white")
ax_d.add_patch(sc)
ax_d.text(0.625, 0.302, "162 stable single-copy", ha="center", va="center", fontsize=6.1)
ax_d.text(0.02, 0.01, "Tier A is nested within Tier B, which is nested within Tier C.\nTier B is the primary downstream set.",
          ha="left", va="bottom", fontsize=5.9, color=COL["mid"])
panel_label(ax_d, "d")

# e: MCRII-associated candidate modules
e = e.copy()
e["y"] = np.arange(len(e), 0, -1) - 1
tier2_y = e.loc[e.tier_label == "Tier 2", "y"]
if not tier2_y.empty:
    ax_e.axhspan(tier2_y.min() - 0.45, tier2_y.max() + 0.45, color=COL["orange"], alpha=0.06, linewidth=0)
for _, row in e.iterrows():
    color = COL["teal"] if row.tier_label == "Tier 1" else COL["orange"]
    ax_e.plot([row.control_prevalence, row.case_prevalence], [row.y, row.y], color=color, linewidth=1.0, zorder=1)
    ax_e.scatter(row.control_prevalence, row.y, s=22, facecolor="white", edgecolor=COL["dark"], linewidth=0.7, zorder=3)
    linked = bool(row.repeated_MCRII_neighborhood_linkage)
    marker = "D" if linked else "o"
    ax_e.scatter(row.case_prevalence, row.y, s=28 if linked else 24, marker=marker,
                 facecolor=color, edgecolor="white", linewidth=0.55, zorder=4)
    ax_e.text(-0.60, row.y, row.module_label, ha="left", va="center", fontsize=5.95,
              fontweight="bold" if linked else "normal")
    ax_e.text(1.055, row.y, row.phylo_q_label, ha="left", va="center", fontsize=5.8, color=COL["mid"])
for after_order in [4, 5, 6, 9]:
    row_y = e.loc[e.display_order == after_order, "y"].iloc[0]
    ax_e.hlines(row_y - 0.5, -0.60, 1.13, color=COL["pale"], linewidth=0.7, zorder=0)
ax_e.set_title("MCRII-associated accessory candidate modules", loc="left", pad=5)
ax_e.text(0.0, 0.995,
          "17 MCRII+ versus 59 MCRI-only clusters; Tier 1: q_phylo < 0.10 plus matched support",
          transform=ax_e.transAxes, va="top", ha="left", fontsize=6.0, color=COL["dark"])
ax_e.text(1.055, 12.35, "q_phylo", ha="left", va="center", fontsize=5.9, color=COL["mid"])
ax_e.set_xlim(-0.62, 1.16)
ax_e.set_ylim(-1.05, 13.25)
ax_e.set_yticks([])
ax_e.set_xticks([0, 0.25, 0.50, 0.75, 1.00])
ax_e.set_xticklabels(["0", "25", "50", "75", "100"])
ax_e.set_xlabel("ANI-cluster prevalence (%)")
# Manual legend in the reserved header band.
ax_e.scatter(0.02, 12.35, s=20, facecolor="white", edgecolor=COL["dark"], linewidth=0.7, clip_on=False)
ax_e.text(0.045, 12.35, "MCRI-only", va="center", ha="left", fontsize=5.9)
ax_e.scatter(0.39, 12.35, s=22, facecolor=COL["teal"], edgecolor="white", linewidth=0.55, clip_on=False)
ax_e.text(0.415, 12.35, "MCRII+, Tier 1", va="center", ha="left", fontsize=5.9)
ax_e.scatter(0.72, 12.35, s=22, facecolor=COL["orange"], edgecolor="white", linewidth=0.55, clip_on=False)
ax_e.text(0.745, 12.35, "MCRII+, Tier 2", va="center", ha="left", fontsize=5.9)
ax_e.text(-0.60, -0.52,
          "* OG0002535 was within 20 kb of MCRII in all 8 family-positive clusters; other modules were distal/lineage-associated.",
          ha="left", va="center", fontsize=5.45, color=COL["mid"])
clean_axis(ax_e, keep_left=False)
panel_label(ax_e, "e")

base = OUT / "Figure2_pangenome_integration_v02"
fig.savefig(base.with_suffix(".pdf"), dpi=600)
fig.savefig(base.with_suffix(".svg"), dpi=600)
fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
fig.savefig(OUT / "Figure2_pangenome_integration_preview_v02.png", dpi=220, facecolor="white")

for letter, ax in [("a", ax_a), ("b", ax_b), ("c", ax_c), ("d", ax_d), ("e", ax_e)]:
    extent = ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted())
    fig.savefig(OUT / f"panel_{letter}_v02.png", dpi=300, facecolor="white",
                bbox_inches=extent.expanded(1.13, 1.18))

plt.close(fig)
print(f"[DONE] Figure 2 v02 outputs written to {OUT}")
