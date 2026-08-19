#!/usr/bin/env python3
"""Render the Figure 2 pangenome-robustness supplementary figure."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

from figure2_supp_style_v01 import COL, clean_axis, panel_label, setup_style

PACKAGE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd().resolve()
SRC = PACKAGE / "source_data"
OUT = PACKAGE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
setup_style(7.0)

acc = pd.read_csv(SRC / "Figure2_supp_pangenome_accumulation_summary_v01.tsv", sep="\t")
heaps = pd.read_csv(SRC / "Figure2_supp_heaps_fit_replicates_v01.tsv", sep="\t")
heaps_summary = pd.read_csv(SRC / "Figure2_supp_heaps_fit_summary_v01.tsv", sep="\t")
prev = pd.read_csv(SRC / "Figure2_supp_prevalence_threshold_sensitivity_v01.tsv", sep="\t")

universe_order = ["complete_family_universe", "assigned_orthogroups", "assigned_non_short_dominated"]
universe_label = {
    "complete_family_universe": "Complete universe",
    "assigned_orthogroups": "Assigned families",
    "assigned_non_short_dominated": "QC assigned families",
}
universe_color = {
    "complete_family_universe": COL["orange"],
    "assigned_orthogroups": COL["bluegrey"],
    "assigned_non_short_dominated": COL["blue"],
}
cohort_color = {"R146_ALL_MEMBER_CLUSTER": COL["blue"], "R85_HQMQ_CLUSTER": COL["orange"]}
cohort_label = {"R146_ALL_MEMBER_CLUSTER": "All ANI clusters", "R85_HQMQ_CLUSTER": "HQ/MQ-supported clusters"}

fig = plt.figure(figsize=(183 / 25.4, 142 / 25.4))
gs = fig.add_gridspec(2, 2, left=0.075, right=0.985, bottom=0.105, top=0.955, wspace=0.34, hspace=0.42)
ax_a = fig.add_subplot(gs[0, 0])
ax_b = fig.add_subplot(gs[0, 1])
ax_c = fig.add_subplot(gs[1, 0])
ax_d = fig.add_subplot(gs[1, 1])

# a: family-universe accumulation.
for uni in universe_order:
    sub = acc[(acc.cohort_id == "R146_ALL_MEMBER_CLUSTER") & (acc.universe == uni)].sort_values("sampled_units")
    x = sub.sampled_units.to_numpy()
    ax_a.fill_between(x, sub.cumulative_families_q025.to_numpy(), sub.cumulative_families_q975.to_numpy(),
                      color=universe_color[uni], alpha=0.11, linewidth=0)
    ax_a.plot(x, sub.cumulative_families_mean.to_numpy(), color=universe_color[uni], linewidth=1.15,
              label=universe_label[uni])
    final = sub.iloc[-1]
    ax_a.text(final.sampled_units + 1.5, final.cumulative_families_mean,
              f"{int(final.cumulative_families_mean):,}", color=universe_color[uni], va="center", fontsize=5.8)
ax_a.set_title("Pangenome accumulation is sensitive to family definition", loc="left", pad=5)
ax_a.set_xlabel("ANI99/AF50 clusters sampled")
ax_a.set_ylabel("Cumulative families")
ax_a.set_xlim(0, 158)
ax_a.set_ylim(0, 18750)
ax_a.set_xticks([0, 25, 50, 75, 100, 125, 150])
ax_a.set_yticks([0, 5000, 10000, 15000])
ax_a.legend(frameon=False, loc="upper left", handlelength=2.2)
clean_axis(ax_a)
panel_label(ax_a, "a")

# b: Heaps gamma distributions.
positions = []
labels = []
for j, uni in enumerate(universe_order):
    for k, cohort in enumerate(["R146_ALL_MEMBER_CLUSTER", "R85_HQMQ_CLUSTER"]):
        pos = j * 2.2 + k * 0.68 + 1.0
        positions.append((pos, uni, cohort))
        vals = heaps[(heaps.universe == uni) & (heaps.cohort_id == cohort)]["heaps_gamma_cumulative"].to_numpy()
        violin = ax_b.violinplot([vals], positions=[pos], widths=0.52, showextrema=False)
        body = violin["bodies"][0]
        body.set_facecolor(cohort_color[cohort])
        body.set_edgecolor("none")
        body.set_alpha(0.22)
        q025, med, q975 = np.quantile(vals, [0.025, 0.5, 0.975])
        ax_b.vlines(pos, q025, q975, color=cohort_color[cohort], linewidth=1.0)
        ax_b.hlines(med, pos - 0.20, pos + 0.20, color=cohort_color[cohort], linewidth=1.5)
        ax_b.scatter([pos], [med], s=12, color=cohort_color[cohort], edgecolor="white", linewidth=0.4, zorder=3)
    labels.append(j * 2.2 + 1.34)
ax_b.axhline(0, color=COL["light"], linewidth=0.6)
ax_b.set_title("Open-pangenome signal persists after QC", loc="left", pad=5)
ax_b.set_ylabel("Heaps' gamma across 500 permutations")
ax_b.set_xticks(labels)
ax_b.set_xticklabels(["Complete\nuniverse", "Assigned\nfamilies", "QC assigned\nfamilies"])
ax_b.set_ylim(0.15, 0.82)
ax_b.set_xlim(0.45, 6.45)
handles = [mpl.lines.Line2D([0], [0], marker="o", linestyle="", color=cohort_color[c],
                           label=cohort_label[c], markersize=4.5) for c in cohort_color]
ax_b.legend(handles=handles, frameon=False, loc="upper right", handletextpad=0.3)
clean_axis(ax_b)
panel_label(ax_b, "b")

# c: strict-core erosion.
for cohort in ["R146_ALL_MEMBER_CLUSTER", "R85_HQMQ_CLUSTER"]:
    sub = acc[(acc.cohort_id == cohort) & (acc.universe == "assigned_non_short_dominated")].sort_values("sampled_units")
    x = sub.sampled_units.to_numpy()
    ax_c.fill_between(x, sub.strict_core_families_q025.to_numpy(), sub.strict_core_families_q975.to_numpy(),
                      color=cohort_color[cohort], alpha=0.12, linewidth=0)
    ax_c.plot(x, sub.strict_core_families_mean.to_numpy(), color=cohort_color[cohort], linewidth=1.15,
              label=cohort_label[cohort])
    final = sub.iloc[-1]
    ax_c.scatter([final.sampled_units], [final.strict_core_families_mean], s=16, color=cohort_color[cohort], zorder=3)
    ax_c.text(final.sampled_units - 2, final.strict_core_families_mean + 52,
              f"final = {int(round(final.strict_core_families_mean))}", color=cohort_color[cohort],
              ha="right", va="bottom", fontsize=5.8)
ax_c.set_title("Strict core erodes with lower-quality clusters", loc="left", pad=5)
ax_c.set_xlabel("ANI99/AF50 clusters sampled")
ax_c.set_ylabel("Strict-core QC families")
ax_c.set_xlim(0, 150)
ax_c.set_ylim(0, 1700)
ax_c.set_xticks([0, 25, 50, 75, 100, 125, 150])
ax_c.set_yticks([0, 500, 1000, 1500])
ax_c.legend(frameon=False, loc="upper right")
clean_axis(ax_c)
panel_label(ax_c, "c")

# d: prevalence-threshold sensitivity heatmap.
cohort_order = ["R447_ALL_TARGET", "R263_HQMQ", "R146_ALL_MEMBER_CLUSTER", "R85_HQMQ_CLUSTER"]
threshold_order = [0.90, 0.95, 0.99, 1.00]
piv = prev.pivot(index="cohort_id", columns="minimum_prevalence_fraction", values="family_count").loc[cohort_order, threshold_order]
arr = piv.to_numpy(dtype=float)
img = ax_d.imshow(arr + 1, norm=LogNorm(vmin=1, vmax=max(1000, arr.max() + 1)), cmap="Blues", aspect="auto")
for i in range(arr.shape[0]):
    for j in range(arr.shape[1]):
        val = int(arr[i, j])
        color = "white" if (arr[i, j] + 1) > 120 else COL["dark"]
        ax_d.text(j, i, f"{val:,}", ha="center", va="center", fontsize=6.4,
                  fontweight="bold" if threshold_order[j] == 0.95 else "normal", color=color)
row_labels = [prev.loc[prev.cohort_id == c, "cohort_label"].iloc[0] for c in cohort_order]
ax_d.set_yticks(range(len(cohort_order)))
ax_d.set_yticklabels(row_labels)
ax_d.set_xticks(range(len(threshold_order)))
ax_d.set_xticklabels([">=90%", ">=95%", ">=99%", "100%"])
ax_d.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, length=0)
ax_d.set_title("Persistent-family counts vary with cohort definition", loc="left", pad=6)
ax_d.set_xlabel("")
for spine in ax_d.spines.values():
    spine.set_visible(False)
ax_d.text(0.0, -0.20, "Counts use the 6,777 assigned, non-short-dominated families; bold values mark the 95% threshold.",
          transform=ax_d.transAxes, fontsize=5.4, color=COL["mid"], ha="left", va="top", wrap=True)
panel_label(ax_d, "d", x=-0.10, y=1.12)

base = OUT / "Figure2_supp_pangenome_robustness_v01"
fig.savefig(base.with_suffix(".pdf"), dpi=600)
fig.savefig(base.with_suffix(".svg"), dpi=600)
fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
fig.savefig(base.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(OUT / "Figure2_supp_pangenome_robustness_preview_v01.png", dpi=220, facecolor="white")
plt.close(fig)
