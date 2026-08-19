#!/usr/bin/env python3
from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.transforms import Bbox
from Bio import Phylo
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "source_data"
OUTPUT = ROOT / "outputs"
QA = ROOT / "QA"

MCR_LEVELS = [
    "MCRI only",
    "MCRI + MCRII",
    "MCRII only",
    "McrA fragmented / unresolved",
    "Other MCR subunits only",
    "No MCR signal",
]
MCR_COLORS = {
    "MCRI only": "#2F6875",
    "MCRI + MCRII": "#77548C",
    "MCRII only": "#B94A48",
    "McrA fragmented / unresolved": "#D49A35",
    "Other MCR subunits only": "#8E969C",
    "No MCR signal": "#E3E6E8",
}
QUALITY_LEVELS = ["HQ", "MQ", "Below MQ"]
QUALITY_COLORS = {"HQ": "#233B5D", "MQ": "#7F9DB6", "Below MQ": "#D9E2E8"}
SOURCE_LEVELS = [
    "RGMC",
    "CRMC",
    "Ruminant archaeome",
    "RMAG2809",
    "RMAG5514",
    "Hungate1000",
    "Japanese Black cattle",
    "Other",
]
SOURCE_COLORS = {
    "RGMC": "#4C78A8",
    "CRMC": "#E17C35",
    "Ruminant archaeome": "#5A9E6F",
    "RMAG2809": "#9B6FA6",
    "RMAG5514": "#C15E58",
    "Hungate1000": "#5D9EA0",
    "Japanese Black cattle": "#C6924F",
    "Other": "#B7B7B7",
}
FEATURE_COLORS = {
    "C452A A": "#8C1D40",
    "C452A B": "#BC5A72",
    "C452A C": "#D9A6B4",
    "mcrDG fusion": "#222222",
}
SOURCE_AUDIT_COLORS = {
    "ruminant gut archaeome": "#197C80",
    "RGMC": "#5D83B2",
    "RUG2": "#8068A0",
    "CRMC": "#EC8A3B",
    "Other": "#C8CDD2",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.2,
            "axes.linewidth": 0.65,
            "axes.labelcolor": "#30343B",
            "xtick.color": "#59616A",
            "ytick.color": "#30343B",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def panel_tag(ax, label: str, x: float = -0.08, y: float = 1.03) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top")


def grouped_source_composition(sources: pd.DataFrame) -> pd.DataFrame:
    grouped = sources.iloc[:4].copy()
    return pd.concat(
        [
            grouped,
            pd.DataFrame(
                {
                    "source": ["Other"],
                    "count": [int(sources.iloc[4:]["count"].sum())],
                    "percent_of_1119": [float(sources.iloc[4:]["percent_of_1119"].sum())],
                    "resource_type": ["six smaller catalogues and isolate sources"],
                }
            ),
        ],
        ignore_index=True,
    )


def draw_genome_disc(parent, bounds, color: str, edge: str, seed_shift: float = 0.0) -> None:
    node = parent.inset_axes(bounds)
    node.set_xlim(0, 1)
    node.set_ylim(0, 1)
    node.set_aspect("equal", adjustable="box")
    node.set_axis_off()
    node.add_patch(patches.Circle((0.5, 0.5), 0.47, facecolor="white", edgecolor=edge, lw=1.05))
    segments = [
        (0.20, 0.70, 0.40), (0.46, 0.78, 0.62), (0.62, 0.70, 0.82),
        (0.14, 0.58, 0.32), (0.36, 0.58, 0.61), (0.67, 0.58, 0.86),
        (0.21, 0.47, 0.46), (0.51, 0.47, 0.72), (0.11, 0.36, 0.29),
        (0.34, 0.36, 0.57), (0.64, 0.36, 0.88), (0.18, 0.25, 0.41),
        (0.47, 0.25, 0.67), (0.28, 0.16, 0.50), (0.58, 0.16, 0.80),
    ]
    for index, (x1, y, x2) in enumerate(segments):
        offset = seed_shift * ((index % 3) - 1)
        node.plot([x1, x2], [y + offset, y + offset], color=color, lw=1.25, solid_capstyle="round")


def draw_cluster_disc(parent, bounds) -> None:
    node = parent.inset_axes(bounds)
    node.set_xlim(0, 1)
    node.set_ylim(0, 1)
    node.set_aspect("equal", adjustable="box")
    node.set_axis_off()
    node.add_patch(patches.Circle((0.5, 0.5), 0.47, facecolor="white", edgecolor="#16767A", lw=1.05))
    clusters = [
        ((0.32, 0.35), "#2A8C91", 1.0),
        ((0.55, 0.72), "#47A0A4", 1.0),
        ((0.73, 0.47), "#9AC7CA", 0.82),
        ((0.58, 0.25), "#BDD9DB", 0.72),
    ]
    offsets = [(-0.08, 0.02), (0.00, 0.08), (0.08, 0.01), (0.03, -0.08), (-0.06, -0.07)]
    for (cx, cy), color, alpha in clusters:
        node.add_patch(patches.Circle((cx, cy), 0.145, facecolor=color, edgecolor=color, alpha=0.16, lw=0.7))
        for dx, dy in offsets:
            node.add_patch(
                patches.Circle(
                    (cx + dx, cy + dy),
                    0.035,
                    facecolor=color,
                    edgecolor="#16767A",
                    alpha=alpha,
                    lw=0.55,
                )
            )
            node.add_patch(patches.Circle((cx + dx, cy + dy), 0.010, facecolor="white", edgecolor="none"))


def draw_panel_a(
    ax,
    flow: pd.DataFrame,
    sources: pd.DataFrame,
    quality_stages: pd.DataFrame,
    derep: pd.DataFrame,
) -> None:
    ax.set_axis_off()
    panel_tag(ax, "a", -0.055, 1.015)
    ax.text(0.00, 1.005, "Public rumen/foregut genome resources", transform=ax.transAxes, fontsize=8.8, fontweight="bold", va="top", color="#17252D")
    ax.text(0.00, 0.942, "10 public resources   |   1,119 candidate genomes", transform=ax.transAxes, fontsize=6.6, va="top", color="#4F5B64")

    grouped = grouped_source_composition(sources)
    x0, bar_w, y_bar, h_bar = 0.00, 1.00, 0.850, 0.058
    running = x0
    for _, row in grouped.iterrows():
        width = bar_w * float(row["count"]) / 1119.0
        color = SOURCE_AUDIT_COLORS[row["source"]]
        ax.add_patch(patches.Rectangle((running, y_bar), width, h_bar, transform=ax.transAxes, facecolor=color, edgecolor="white", lw=0.55))
        centre = running + width / 2
        source_label = "Ruminant gut archaeome" if row["source"] == "ruminant gut archaeome" else row["source"]
        label_color = "#71331D" if row["source"] == "CRMC" else "#17252D"
        ax.text(centre, 0.818, source_label, transform=ax.transAxes, ha="center", va="top", fontsize=5.25, color=label_color)
        ax.text(centre, 0.774, f"{int(row['count'])} ({float(row['percent_of_1119']):.1f}%)", transform=ax.transAxes, ha="center", va="top", fontsize=4.75, color="#17252D")
        running += width

    band = patches.Polygon(
        [(0.105, 0.590), (0.455, 0.545), (0.885, 0.535), (0.885, 0.400), (0.455, 0.395), (0.105, 0.345)],
        closed=True,
        transform=ax.transAxes,
        facecolor="#C6E0E2",
        edgecolor="none",
        alpha=0.68,
        zorder=0,
    )
    ax.add_patch(band)

    draw_genome_disc(ax, [0.035, 0.335, 0.150, 0.265], "#AEB6BF", "#89939D", seed_shift=0.004)
    draw_genome_disc(ax, [0.425, 0.335, 0.150, 0.265], "#4F7189", "#7D8B96", seed_shift=-0.003)
    draw_cluster_disc(ax, [0.815, 0.335, 0.150, 0.265])

    ax.text(0.110, 0.704, "Source candidates", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.9, color="#17252D")
    ax.text(0.110, 0.623, "1,119", transform=ax.transAxes, ha="center", va="bottom", fontsize=13.2, fontweight="bold", color="#101920")

    ax.text(0.500, 0.724, "GTDB-confirmed", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.9, color="#17252D")
    ax.text(0.500, 0.701, r"$\it{Methanobrevibacter}$ sensu lato", transform=ax.transAxes, ha="center", va="top", fontsize=5.65, color="#17252D")
    ax.text(0.500, 0.623, "447", transform=ax.transAxes, ha="center", va="bottom", fontsize=13.2, fontweight="bold", color="#101920")
    ax.text(0.500, 0.613, "(39.9% retained)", transform=ax.transAxes, ha="center", va="top", fontsize=4.7, color="#17252D")

    ax.text(0.890, 0.687, "Target population clusters\nANI99 / AF50", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.9, color="#17252D", linespacing=1.02)
    ax.text(0.890, 0.623, "146", transform=ax.transAxes, ha="center", va="bottom", fontsize=13.2, fontweight="bold", color="#101920")

    for x1, x2, label in (
        (0.205, 0.400, "GTDB taxonomy\nconfirmation"),
        (0.595, 0.790, "ANI99 / AF50\nclustering"),
    ):
        ax.text((x1 + x2) / 2, 0.515, label, transform=ax.transAxes, ha="center", va="bottom", fontsize=5.25, color="#17252D", linespacing=1.05)
        ax.add_patch(
            patches.FancyArrowPatch(
                (x1 + 0.018, 0.455),
                (x2 - 0.018, 0.455),
                transform=ax.transAxes,
                arrowstyle="->",
                mutation_scale=8,
                linewidth=0.70,
                color="#17252D",
            )
        )

    derep_index = derep.set_index("metric")
    branch = patches.FancyBboxPatch(
        (0.205, 0.270),
        0.590,
        0.095,
        boxstyle="round,pad=0.010,rounding_size=0.026",
        linewidth=0.65,
        linestyle=(0, (2, 2)),
        edgecolor="#7A8790",
        facecolor="white",
        transform=ax.transAxes,
    )
    ax.add_patch(branch)
    mini = [(0.235, 0.311), (0.247, 0.330), (0.259, 0.306), (0.244, 0.290), (0.266, 0.326)]
    for x, y in mini:
        ax.add_patch(patches.Circle((x, y), 0.008, transform=ax.transAxes, facecolor="#B8BEC4", edgecolor="#9EA6AD", lw=0.35))
        ax.add_patch(patches.Circle((x, y), 0.0025, transform=ax.transAxes, facecolor="white", edgecolor="none"))
    ax.text(0.285, 0.337, "All-candidate dereplication", transform=ax.transAxes, ha="left", va="center", fontsize=5.45, color="#17252D")
    ax.text(0.285, 0.296, f"{int(derep_index.loc['candidate_ANI99_AF50_clusters', 'count'])}", transform=ax.transAxes, ha="left", va="center", fontsize=7.7, fontweight="bold", color="#17252D")
    ax.text(0.337, 0.296, "ANI99/AF50 clusters", transform=ax.transAxes, ha="left", va="center", fontsize=5.25, color="#17252D")
    ax.text(0.505, 0.296, "|", transform=ax.transAxes, ha="center", va="center", fontsize=5.5, color="#7A8790")
    ax.text(0.525, 0.296, f"{int(derep_index.loc['representatives_replaced_after_quality_review', 'count'])}", transform=ax.transAxes, ha="left", va="center", fontsize=7.7, fontweight="bold", color="#17252D")
    ax.text(0.568, 0.296, "representatives revised after QC (14.1%)", transform=ax.transAxes, ha="left", va="center", fontsize=4.85, color="#17252D")

    ax.text(0.00, 0.225, "Genome quality (CheckM2)", transform=ax.transAxes, fontsize=6.2, fontweight="bold", color="#17252D")
    legend_x = [0.355, 0.455, 0.575]
    for x, label in zip(legend_x, QUALITY_LEVELS):
        ax.add_patch(patches.Rectangle((x, 0.210), 0.018, 0.020, transform=ax.transAxes, facecolor=QUALITY_COLORS[label], edgecolor="none"))
        ax.text(x + 0.024, 0.220, label, transform=ax.transAxes, va="center", fontsize=4.55, color="#17252D")

    row_names = {
        "source candidates (n=1,119)": "Source (1,119)",
        "GTDB-confirmed genomes (n=447)": "Target (447)",
        "cluster representatives (n=146)": "Representatives (146)",
    }
    for y, (dataset, frame) in zip([0.146, 0.085, 0.024], quality_stages.groupby("dataset", sort=False)):
        ax.text(0.145, y + 0.021, row_names[dataset], transform=ax.transAxes, ha="right", va="center", fontsize=4.8, color="#17252D")
        running = 0.165
        total = frame["count"].sum()
        for _, row in frame.iterrows():
            width = 0.835 * float(row["count"]) / float(total)
            ax.add_patch(patches.Rectangle((running, y), width, 0.043, transform=ax.transAxes, facecolor=QUALITY_COLORS[row["quality_label"]], edgecolor="white", lw=0.45))
            color = "white" if row["quality_label"] in {"HQ", "MQ"} else "#17252D"
            ax.text(running + width / 2, y + 0.0215, f"{float(row['percent']):.1f}%", transform=ax.transAxes, ha="center", va="center", fontsize=4.75, color=color, fontweight="bold" if row["quality_label"] == "HQ" else "normal")
            running += width


def write_panel_a_display_registry(
    sources: pd.DataFrame,
    quality_stages: pd.DataFrame,
    derep: pd.DataFrame,
) -> Path:
    rows: list[dict[str, object]] = []
    grouped = grouped_source_composition(sources)
    for order, row in grouped.iterrows():
        rows.append(
            {
                "section": "source_composition",
                "item": row["source"],
                "count": int(row["count"]),
                "denominator": 1119,
                "percent": float(row["percent_of_1119"]),
                "display_order": int(order) + 1,
                "note": row["resource_type"],
            }
        )
    flow_rows = [
        ("source_candidates", 1119, 1119, 100.0, "frozen candidate collection"),
        ("GTDB_confirmed_Methanobrevibacter", 447, 1119, 100.0 * 447 / 1119, "Methanobrevibacter sensu lato"),
        ("target_ANI99_AF50_clusters", 146, 447, 100.0 * 146 / 447, "target population clusters"),
    ]
    for order, (item, count, denominator, percent, note) in enumerate(flow_rows, start=1):
        rows.append(
            {
                "section": "candidate_to_target_flow",
                "item": item,
                "count": count,
                "denominator": denominator,
                "percent": percent,
                "display_order": order,
                "note": note,
            }
        )
    derep_index = derep.set_index("metric")
    for order, item in enumerate(
        ["candidate_ANI99_AF50_clusters", "representatives_replaced_after_quality_review"],
        start=1,
    ):
        row = derep_index.loc[item]
        rows.append(
            {
                "section": "all_candidate_dereplication",
                "item": item,
                "count": int(row["count"]),
                "denominator": int(row["denominator"]),
                "percent": float(row["percent"]),
                "display_order": order,
                "note": row["note"],
            }
        )
    for dataset_order, (dataset, frame) in enumerate(quality_stages.groupby("dataset", sort=False), start=1):
        total = int(frame["count"].sum())
        for quality_order, (_, row) in enumerate(frame.iterrows(), start=1):
            rows.append(
                {
                    "section": "CheckM2_quality",
                    "item": f"{dataset} | {row['quality_label']}",
                    "count": int(row["count"]),
                    "denominator": total,
                    "percent": float(row["percent"]),
                    "display_order": 10 * dataset_order + quality_order,
                    "note": "analysis tier; not a complete MIMAG classification",
                }
            )
    output = INPUT / "Figure1a_display_registry_v05.tsv"
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
    return output


def draw_panel_c(ax, state: pd.DataFrame) -> None:
    data = state.set_index("MCR_state_label").loc[MCR_LEVELS].iloc[::-1]
    y = np.arange(len(data))
    ax.barh(y, data["ANI99_cluster_count"], color=[MCR_COLORS[x] for x in data.index], height=0.60)
    for yi, (_, row) in zip(y, data.iterrows()):
        ax.text(float(row["ANI99_cluster_count"]) + 1.2, yi, f"{int(row['ANI99_cluster_count'])}  ({100 * row['cluster_fraction']:.1f}%)", va="center", fontsize=6.7, color="#30343B")
    display_labels = {
        "McrA fragmented / unresolved": "McrA fragmented /\nunresolved",
        "Other MCR subunits only": "Other MCR\nsubunits only",
    }
    ax.set_yticks(y, [display_labels.get(x, x) for x in data.index])
    ax.set_xlim(0, 82)
    ax.set_xticks([0, 20, 40, 60, 80])
    ax.set_xlabel("ANI99/AF50 clusters")
    ax.grid(axis="x", color="#ECEEEF", lw=0.45)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, labelsize=6.4)
    panel_tag(ax, "c", -0.12, 1.05)


def draw_panel_d(ax, audit: pd.DataFrame) -> None:
    data = audit.iloc[::-1].copy()
    y = np.arange(len(data))
    labels = [x.replace("\n", "\n") for x in data["short_label"]]
    ax.hlines(y, 0, data["ANI99_cluster_count"], color="#CBD0D4", lw=1.3)
    ax.scatter(data["ANI99_cluster_count"], y, s=34, color="#4D6675", edgecolor="white", lw=0.5, zorder=3)
    for yi, (_, row) in zip(y, data.iterrows()):
        ax.text(float(row["ANI99_cluster_count"]) + 1.1, yi, f"{int(row['ANI99_cluster_count'])}  ({100 * row['cluster_fraction']:.1f}%)", va="center", fontsize=6.7, color="#30343B")
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 50)
    ax.set_xticks([0, 10, 20, 30, 40, 50])
    ax.set_xlabel("ANI99/AF50 clusters")
    ax.grid(axis="x", color="#ECEEEF", lw=0.45)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, labelsize=6.2)
    panel_tag(ax, "d", -0.12, 1.05)


def tree_coordinates(tree, tip_y: dict[str, float]):
    x = {}
    y = {}

    def assign_x(clade, parent_x=0.0):
        here = parent_x + float(clade.branch_length or 0.0)
        x[clade] = here
        for child in clade.clades:
            assign_x(child, here)

    def assign_y(clade):
        if clade.is_terminal():
            y[clade] = tip_y[clade.name]
        else:
            child_y = [assign_y(c) for c in clade.clades]
            y[clade] = (min(child_y) + max(child_y)) / 2.0
        return y[clade]

    assign_x(tree.root)
    assign_y(tree.root)
    return x, y


def draw_tree_panel(spec, tree, meta: pd.DataFrame, tip_order: pd.DataFrame) -> None:
    sub = GridSpecFromSubplotSpec(1, 5, subplot_spec=spec, width_ratios=[4.7, 0.48, 0.48, 0.48, 3.9], wspace=0.13)
    tree_ax = plt.subplot(sub[0, 0])
    mcr_ax = plt.subplot(sub[0, 1], sharey=tree_ax)
    qc_ax = plt.subplot(sub[0, 2], sharey=tree_ax)
    source_ax = plt.subplot(sub[0, 3], sharey=tree_ax)
    size_ax = plt.subplot(sub[0, 4], sharey=tree_ax)

    tip_y = dict(zip(tip_order["species_tree_tip"], tip_order["y"].astype(float)))
    x, y = tree_coordinates(tree, tip_y)
    for clade in tree.find_clades(order="preorder"):
        if clade.clades:
            ys = [y[c] for c in clade.clades]
            tree_ax.plot([x[clade], x[clade]], [min(ys), max(ys)], color="#AEB4B9", lw=0.34, solid_capstyle="butt")
            for child in clade.clades:
                tree_ax.plot([x[clade], x[child]], [y[child], y[child]], color="#AEB4B9", lw=0.34, solid_capstyle="butt")

    meta_y = meta.set_index("species_tree_tip").loc[tip_order["species_tree_tip"]].copy()
    ys = tip_order["y"].to_numpy(float)
    tree_ax.scatter(
        [x[t] for t in tree.get_terminals()],
        [y[t] for t in tree.get_terminals()],
        s=5.2,
        c=[MCR_COLORS[meta.set_index("species_tree_tip").loc[t.name, "MCR_state_label"]] for t in tree.get_terminals()],
        edgecolors="white",
        linewidths=0.18,
        zorder=3,
    )
    tree_ax.set_ylim(0.4, 146.6)
    tree_ax.set_xlim(0, max(x.values()) * 1.05)
    tree_ax.set_xticks([0.000, 0.025, 0.050, 0.075])
    tree_ax.set_xlabel("Substitutions per site", fontsize=6.4)
    tree_ax.tick_params(axis="x", labelsize=5.8, length=2)
    tree_ax.tick_params(axis="y", left=False, labelleft=False)
    tree_ax.spines[["top", "right", "left"]].set_visible(False)
    panel_tag(tree_ax, "b", -0.02, 0.995)

    def tiles(ax, values, colors, title):
        for yi, value in zip(ys, values):
            ax.add_patch(patches.Rectangle((0.06, yi - 0.46), 0.88, 0.92, facecolor=colors[value], edgecolor="white", lw=0.08))
        ax.set_xlim(0, 1)
        ax.set_ylim(0.4, 146.6)
        ax.set_title(title, fontsize=5.35, fontweight="bold", color="#3E454C", pad=5)
        ax.set_axis_off()

    tiles(mcr_ax, meta_y["MCR_state_label"], MCR_COLORS, "MCR")
    tiles(qc_ax, meta_y["quality_label"], QUALITY_COLORS, "QC")
    tiles(source_ax, meta_y["source_label"], SOURCE_COLORS, "Src")

    bars = meta_y["cluster_size_log2"].to_numpy(float)
    size_ax.hlines(ys, 0, bars, color="#6D7881", lw=1.0)
    size_ax.set_xlim(0, max(bars) + 5.5)
    size_ax.set_ylim(0.4, 146.6)
    size_ax.set_xticks([0, 2, 4, 6], ["0", "3", "15", "63"])
    size_ax.set_xlabel("Genomes", fontsize=6.3)
    size_ax.set_title("Cluster size", fontsize=6.8, fontweight="bold", color="#3E454C", pad=5)
    size_ax.tick_params(axis="x", labelsize=5.7, length=2)
    size_ax.tick_params(axis="y", left=False, labelleft=False)
    size_ax.spines[["top", "right", "left"]].set_visible(False)

    feature_rows = meta_y[meta_y["feature_label"].fillna("").ne("")]
    label_x = max(bars) + 0.30
    offsets = {"STAR_ANI99_AF50_CL0002": 1.0, "STAR_ANI99_AF50_CL0029": -1.0}
    for tip, row in feature_rows.iterrows():
        yi = tip_y[tip]
        ly = yi + offsets.get(row["cluster_id"], 0.0)
        color = FEATURE_COLORS[row["feature_type"]]
        size_ax.scatter([row["cluster_size_log2"]], [yi], s=26, color=color, edgecolor="white", lw=0.35, zorder=4)
        if ly != yi:
            size_ax.plot([row["cluster_size_log2"], label_x - 0.12], [yi, ly], color=color, lw=0.35)
        display_label = f"{row['feature_type']} · {row['short_cluster_id']}"
        size_ax.text(label_x, ly, display_label, ha="left", va="center", fontsize=5.2, fontweight="bold", color=color, clip_on=False)

    return tree_ax, mcr_ax, qc_ax, source_ax, size_ax


def draw_legends(fig) -> None:
    ax = fig.add_axes([0.05, 0.012, 0.90, 0.115])
    ax.set_axis_off()
    ax.text(0.00, 0.94, "MCR state", fontsize=6.5, fontweight="bold", va="top")
    for i, label in enumerate(MCR_LEVELS):
        col, row = divmod(i, 3)
        x = 0.00 + col * 0.23
        y = 0.67 - row * 0.28
        ax.add_patch(patches.Rectangle((x, y - 0.07), 0.018, 0.14, transform=ax.transAxes, facecolor=MCR_COLORS[label], edgecolor="none"))
        ax.text(x + 0.025, y, label, transform=ax.transAxes, va="center", fontsize=5.2)

    ax.text(0.48, 0.94, "Genome quality", fontsize=6.5, fontweight="bold", va="top")
    for i, label in enumerate(QUALITY_LEVELS):
        y = 0.67 - i * 0.28
        ax.add_patch(patches.Rectangle((0.48, y - 0.07), 0.018, 0.14, transform=ax.transAxes, facecolor=QUALITY_COLORS[label], edgecolor="none"))
        ax.text(0.505, y, label, transform=ax.transAxes, va="center", fontsize=5.2)

    ax.text(0.64, 0.94, "Genome catalogue", fontsize=6.5, fontweight="bold", va="top")
    for i, label in enumerate(SOURCE_LEVELS):
        col, row = divmod(i, 4)
        x = 0.64 + col * 0.19
        y = 0.75 - row * 0.20
        ax.add_patch(patches.Rectangle((x, y - 0.055), 0.016, 0.11, transform=ax.transAxes, facecolor=SOURCE_COLORS[label], edgecolor="none"))
        short = {"Ruminant archaeome": "Ruminant arch.", "Japanese Black cattle": "Japanese cattle"}.get(label, label)
        ax.text(x + 0.022, y, short, transform=ax.transAxes, va="center", fontsize=4.8)


def main() -> None:
    style()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    QA.mkdir(parents=True, exist_ok=True)
    flow = pd.read_csv(INPUT / "Figure1_dataset_flow_v01.tsv", sep="\t")
    quality = pd.read_csv(INPUT / "Figure1_quality_counts_v01.tsv", sep="\t")
    sources = pd.read_csv(INPUT / "Figure1_candidate_source_composition_v03.tsv", sep="\t")
    quality_stages = pd.read_csv(INPUT / "Figure1_quality_stage_counts_v03.tsv", sep="\t")
    derep = pd.read_csv(INPUT / "Figure1_candidate_dereplication_audit_v03.tsv", sep="\t")
    state = pd.read_csv(INPUT / "Figure1_MCR_state_counts_v02.tsv", sep="\t")
    audit = pd.read_csv(INPUT / "Figure1_representative_audit_v01.tsv", sep="\t")
    meta = pd.read_csv(INPUT / "Figure1_tree_metadata_v01.tsv", sep="\t")
    fusion_mask = meta["feature_type"].fillna("").eq("mcrDG fusion")
    affected = meta.loc[fusion_mask, ["cluster_id", "species_tree_tip", "feature_label", "feature_type"]].copy()
    expected_affected = {"STAR_ANI99_AF50_CL0002", "STAR_ANI99_AF50_CL0029"}
    if set(affected["cluster_id"]) != expected_affected:
        raise RuntimeError("Figure 1 correction gate failed: unexpected legacy fusion-labelled clusters")
    affected = affected.rename(columns={"feature_label": "legacy_feature_label", "feature_type": "legacy_feature_type"})
    affected["corrected_feature_label"] = ""
    affected["corrected_feature_type"] = ""
    affected["correction_reason"] = "Prodigal code-4 translation artifact; canonical archaeal code-11 resolves separate mcrD and mcrG"
    affected.to_csv(INPUT / "Figure1_REP04_feature_correction_audit_v02.tsv", sep="\t", index=False)
    meta.loc[fusion_mask, ["feature_label", "feature_type"]] = ""
    meta["has_mcrDG_fusion"] = False
    corrected_meta = INPUT / "Figure1_tree_metadata_v02_REP04_corrected.tsv"
    meta.to_csv(corrected_meta, sep="\t", index=False)
    tip_order = pd.read_csv(INPUT / "Figure1_tree_tip_order_v01.tsv", sep="\t")
    tree = Phylo.read(INPUT / "Methanobrevibacter146_species_tree_v01.treefile", "newick")
    panel_a_registry = write_panel_a_display_registry(sources, quality_stages, derep)

    fig = plt.figure(figsize=(7.2, 9.8), facecolor="white")
    outer = GridSpec(2, 1, figure=fig, height_ratios=[0.37, 0.63], left=0.12, right=0.97, top=0.985, bottom=0.16, hspace=0.10)
    ax_a = fig.add_subplot(outer[0, 0])
    lower = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], width_ratios=[0.37, 0.63], wspace=0.12)
    left = GridSpecFromSubplotSpec(2, 1, subplot_spec=lower[0, 0], height_ratios=[1.0, 0.94], hspace=0.32)
    ax_c = fig.add_subplot(left[0, 0])
    ax_d = fig.add_subplot(left[1, 0])
    draw_panel_a(ax_a, flow, sources, quality_stages, derep)
    draw_panel_c(ax_c, state)
    draw_panel_d(ax_d, audit)
    tree_axes = draw_tree_panel(lower[0, 1], tree, meta, tip_order)
    draw_legends(fig)

    stem = OUTPUT / "Figure1_phylogenomic_MCR_landscape_v05_editorial_panel_a"
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    fig.savefig(OUTPUT / "Figure1_phylogenomic_MCR_landscape_v05_editorial_panel_a_preview.png", dpi=180, facecolor="white")

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    panel_dir = OUTPUT / "single_panels" / "Figure01_v05_editorial_panel_a"
    panel_dir.mkdir(parents=True, exist_ok=True)
    panel_axes = {"a": [ax_a], "b": list(tree_axes), "c": [ax_c], "d": [ax_d]}
    for letter, axes in panel_axes.items():
        bbox = Bbox.union([axis.get_tightbbox(renderer) for axis in axes]).expanded(1.05, 1.05)
        bbox_inches = bbox.transformed(fig.dpi_scale_trans.inverted())
        panel_stem = panel_dir / f"Figure01_panel_{letter}_v05_editorial_panel_a"
        for suffix, dpi in (("png", 600), ("pdf", None), ("svg", None)):
            fig.savefig(panel_stem.with_suffix(f".{suffix}"), dpi=dpi, bbox_inches=bbox_inches, pad_inches=0.02, facecolor="white")
    plt.close(fig)

    qa = pd.DataFrame(
        [
            ("species_tree_tips", len(tree.get_terminals()), 146),
            ("tree_metadata_rows", len(meta), 146),
            ("MCR_state_count_sum", int(state["ANI99_cluster_count"].sum()), 146),
            ("representative_quality_count_sum", int(quality["ANI99_cluster_count"].sum()), 146),
            ("candidate_source_count_sum", int(sources["count"].sum()), 1119),
            ("candidate_source_category_count", len(sources), 10),
            ("source_quality_count_sum", int(quality_stages.loc[quality_stages["dataset"].str.startswith("source"), "count"].sum()), 1119),
            ("target_quality_count_sum", int(quality_stages.loc[quality_stages["dataset"].str.startswith("GTDB"), "count"].sum()), 447),
            ("candidate_ANI99_AF50_clusters", int(derep.loc[derep["metric"] == "candidate_ANI99_AF50_clusters", "count"].iloc[0]), 398),
            ("quality_driven_representative_changes", int(derep.loc[derep["metric"] == "representatives_replaced_after_quality_review", "count"].iloc[0]), 56),
            ("selected_tree_labels", int(meta["feature_label"].fillna("").ne("").sum()), 3),
            ("legacy_fusion_labels_removed", int(len(affected)), 2),
            ("remaining_fusion_feature_labels", int(meta["feature_type"].fillna("").eq("mcrDG fusion").sum()), 0),
            ("remaining_has_mcrDG_fusion_flags", int(meta["has_mcrDG_fusion"].astype(bool).sum()), 0),
            ("panel_a_display_registry_rows", len(pd.read_csv(panel_a_registry, sep="\t")), 19),
            ("single_panel_assets", len(list(panel_dir.glob("Figure01_panel_*_v05_editorial_panel_a.*"))), 12),
        ],
        columns=["metric", "observed", "expected"],
    )
    qa["status"] = np.where(qa["observed"] == qa["expected"], "PASS", "FAIL")
    qa_path = QA / "Figure1_v05_editorial_panel_a_data_QA.tsv"
    qa.to_csv(qa_path, sep="\t", index=False)
    if (qa["status"] != "PASS").any():
        raise RuntimeError("Figure 1 data QA failed")

    tracked = [
        Path(__file__).resolve(),
        panel_a_registry,
        corrected_meta,
        qa_path,
        *[
            INPUT / name
            for name in (
                "Figure1_dataset_flow_v01.tsv",
                "Figure1_quality_counts_v01.tsv",
                "Figure1_candidate_source_composition_v03.tsv",
                "Figure1_quality_stage_counts_v03.tsv",
                "Figure1_candidate_dereplication_audit_v03.tsv",
                "Figure1_MCR_state_counts_v02.tsv",
                "Figure1_representative_audit_v01.tsv",
                "Figure1_tree_metadata_v01.tsv",
                "Figure1_tree_tip_order_v01.tsv",
                "Methanobrevibacter146_species_tree_v01.treefile",
            )
        ],
        *[stem.with_suffix(suffix) for suffix in (".png", ".pdf", ".svg")],
        OUTPUT / "Figure1_phylogenomic_MCR_landscape_v05_editorial_panel_a_preview.png",
        *sorted(panel_dir.glob("Figure01_panel_*_v05_editorial_panel_a.*")),
    ]
    manifest = pd.DataFrame(
        [
            {
                "artifact": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in tracked
        ]
    )
    manifest.to_csv(QA / "Figure1_v05_editorial_panel_a_artifact_manifest.tsv", sep="\t", index=False)
    print(stem)


if __name__ == "__main__":
    main()
