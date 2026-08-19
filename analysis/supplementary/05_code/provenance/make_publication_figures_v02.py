#!/usr/bin/env python3
"""Compose publication figures from F430-explicit refinement and PyMOL panels."""

from __future__ import annotations

import os
from pathlib import Path


SCRIPT_PATH = Path(__file__).resolve()
FORMAL_ROOT = SCRIPT_PATH.parents[1]
OUTPUT_ROOT = FORMAL_ROOT / "cofactor_refinement_v02"
CACHE_ROOT = FORMAL_ROOT / ".analysis_cache" / "publication_figures_v02"
CACHE_ROOT.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(CACHE_ROOT / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(CACHE_ROOT))

import matplotlib as mpl
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


RECEPTORS = tuple(f"REP{index:02d}" for index in range(1, 7))
COLORS = {
    "dark": "#1F2937",
    "gray": "#6B7280",
    "light": "#F3F4F6",
    "protein": "#B9BEC6",
    "f430": "#2A9D8F",
    "ligand": "#F28E2B",
    "nickel": "#CC79A7",
    "gate": "#0072B2",
    "anchor": "#009E73",
    "wall": "#7B61A8",
    "clash": "#B2182B",
    "limited": "#D89C00",
}
RESIDUE_ORDER = (
    "site_residue_02",
    "site_residue_07",
    "site_residue_03",
    "site_residue_04",
    "site_residue_01",
    "site_residue_05",
    "site_residue_06",
    "site_residue_08",
)
RESIDUE_LABELS = {
    "site_residue_02": "Tyr D340 (gate)",
    "site_residue_07": "Tyr E367/8 (anchor)",
    "site_residue_03": "Phe D449 (wall)",
    "site_residue_04": "Tyr D450",
    "site_residue_01": "Phe D337",
    "site_residue_05": "Phe E361/E362",
    "site_residue_06": "Ser E365/E366",
    "site_residue_08": "Leu F307",
}
ROLE_COLORS = {
    "site_residue_02": COLORS["gate"],
    "site_residue_07": COLORS["anchor"],
    "site_residue_03": COLORS["wall"],
}


def setup_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.2,
            "axes.linewidth": 0.75,
            "xtick.major.width": 0.75,
            "ytick.major.width": 0.75,
            "pdf.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def save_figure(figure: plt.Figure, stem: str) -> None:
    output = OUTPUT_ROOT / "figures" / "main"
    output.mkdir(parents=True, exist_ok=True)
    figure.savefig(output / f"{stem}.pdf", bbox_inches="tight")
    figure.savefig(output / f"{stem}.png", dpi=600, bbox_inches="tight")
    figure.savefig(
        output / f"{stem}.tiff",
        dpi=600,
        bbox_inches="tight",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(figure)


def status_style(row: pd.Series) -> tuple[str, str]:
    if row.receptor_id == "REP01":
        return COLORS["clash"], "DIAGNOSTIC ONLY"
    if int(row.strict_consensus_count_of_8) == 1:
        return COLORS["limited"], "LIMITED SUPPORT"
    return COLORS["anchor"], "DUAL-SCORE CONSENSUS"


def family_label(value: str) -> str:
    return "OH→Ni" if value == "hydroxyl_toward_Ni" else "nitrate→Ni"


def make_structure_figure(metrics: pd.DataFrame) -> None:
    setup_style()
    metrics = metrics.set_index("receptor_id").reindex(RECEPTORS).reset_index()
    figure, axes = plt.subplots(2, 3, figsize=(7.2, 7.0))
    figure.subplots_adjust(
        left=0.025,
        right=0.985,
        top=0.905,
        bottom=0.125,
        wspace=0.035,
        hspace=0.10,
    )
    for panel_index, (ax, row) in enumerate(
        zip(axes.flat, metrics.itertuples(index=False), strict=True)
    ):
        image = mpimg.imread(row.panel_png)
        # All panels use the same crop, preserving the shared PyMOL camera and scale.
        cropped = image[170:1550, 280:1620]
        ax.imshow(cropped)
        ax.set_axis_off()
        color, status = status_style(pd.Series(row._asdict()))
        ax.add_patch(
            Rectangle(
                (0.0, 0.965),
                1.0,
                0.035,
                transform=ax.transAxes,
                color=color,
                linewidth=0,
                clip_on=False,
            )
        )
        ax.text(
            0.015,
            0.948,
            f"{'ABCDEF'[panel_index]}  {row.receptor_id}",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=10.2,
            fontweight="bold",
            color=COLORS["dark"],
        )
        ax.text(
            0.985,
            0.948,
            status,
            transform=ax.transAxes,
            va="top",
            ha="right",
            fontsize=6.1,
            fontweight="bold",
            color=color,
        )
        ax.text(
            0.015,
            0.895,
            row.display_label,
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=7.4,
            color=COLORS["gray"],
        )
        metric_line = (
            f"{family_label(row.pose_family)}  |  {row.functional_oxygen}-Ni "
            f"{float(row.functional_O_to_Ni_A):.2f} Å  |  retained "
            f"{int(row.strict_consensus_count_of_8)}/8"
        )
        score_line = (
            f"Vina/Vinardo {float(row.vina_score_kcal_mol):+.2f}/"
            f"{float(row.vinardo_score_kcal_mol):+.2f}  |  pose RMSD "
            f"{float(row.vina_vinardo_pose_RMSD_A):.2f} Å"
        )
        ax.text(
            0.5,
            -0.012,
            metric_line,
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=5.9,
            fontweight="bold",
            color=color if row.receptor_id == "REP01" else COLORS["dark"],
            clip_on=False,
        )
        ax.text(
            0.5,
            -0.040,
            score_line,
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=5.6,
            color=COLORS["gray"],
            clip_on=False,
        )

    figure.suptitle(
        "Matched-view F430/3-NOP pocket structures reveal state-dependent local accommodation",
        fontsize=12,
        fontweight="bold",
        y=0.967,
    )
    handles = [
        Line2D([0], [0], color=COLORS["ligand"], linewidth=4, label="3-NOP"),
        Line2D([0], [0], color=COLORS["f430"], linewidth=4, label="F430"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COLORS["nickel"], markeredgecolor=COLORS["nickel"], markersize=6, label="Ni reference"),
        Line2D([0], [0], color=COLORS["anchor"], linewidth=4, label="Tyr E367/E368 anchor"),
        Line2D([0], [0], color=COLORS["gate"], linewidth=4, label="Tyr D340 gate"),
        Line2D([0], [0], color=COLORS["wall"], linewidth=4, label="Phe D449 wall"),
        Line2D([0], [0], color=COLORS["clash"], linewidth=2, linestyle="--", label="REP01 severe contact"),
    ]
    figure.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.054),
        frameon=False,
        ncol=4,
        columnspacing=1.15,
        handlelength=1.7,
    )
    figure.text(
        0.5,
        0.018,
        "Scores are in kcal mol$^{-1}$. REP04 combines the widest access channel with the strongest local retention; "
        "REP06 retains local fit despite a closed-entry metric; REP01 is a non-validated diagnostic pose.",
        ha="center",
        va="bottom",
        fontsize=7.0,
        color=COLORS["dark"],
    )
    save_figure(figure, "Figure5_labelled_F430_3NOP_structures_v02")


def annotate_heatmap(
    ax: plt.Axes,
    values: np.ndarray,
    formatter,
    threshold: float,
) -> None:
    for row_index in range(values.shape[0]):
        for column_index in range(values.shape[1]):
            value = values[row_index, column_index]
            ax.text(
                column_index,
                row_index,
                formatter(value),
                ha="center",
                va="center",
                fontsize=5.8,
                color="white" if value >= threshold else COLORS["dark"],
                fontweight="bold" if row_index < 3 else "normal",
            )


def style_heatmap(
    ax: plt.Axes,
    panel: str,
    title: str,
    show_ylabels: bool = True,
) -> None:
    ax.set_xticks(range(6), ["REP01*", *RECEPTORS[1:]], rotation=32, ha="right")
    ax.get_xticklabels()[0].set_color(COLORS["clash"])
    ax.get_xticklabels()[0].set_fontweight("bold")
    if show_ylabels:
        ax.set_yticks(range(8), [RESIDUE_LABELS[group] for group in RESIDUE_ORDER])
        for tick, group in zip(ax.get_yticklabels(), RESIDUE_ORDER, strict=True):
            tick.set_color(ROLE_COLORS.get(group, COLORS["dark"]))
            tick.set_fontweight("bold" if group in ROLE_COLORS else "normal")
    else:
        ax.set_yticks(range(8), [])
    ax.add_patch(
        Rectangle(
            (-0.5, -0.5),
            1.0,
            8.0,
            fill=False,
            edgecolor=COLORS["clash"],
            linewidth=1.2,
        )
    )
    ax.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 8, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.65, alpha=0.85)
    ax.set_title(title, loc="left", fontweight="bold", pad=7)
    ax.text(-0.10, 1.10, panel, transform=ax.transAxes, fontsize=12.5, fontweight="bold", va="top")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def make_residue_figure(mapping: pd.DataFrame, summary: pd.DataFrame) -> None:
    setup_style()
    mapping["site_residue_group"] = pd.Categorical(
        mapping.site_residue_group,
        categories=RESIDUE_ORDER,
        ordered=True,
    )
    displacement = (
        mapping.pivot(
            index="site_residue_group",
            columns="receptor_id",
            values="sidechain_centroid_displacement_vs_REP04_A",
        )
        .reindex(index=RESIDUE_ORDER, columns=RECEPTORS)
        .to_numpy()
    )
    contacts = (
        mapping.pivot(
            index="site_residue_group",
            columns="receptor_id",
            values="selected_pose_min_distance_A",
        )
        .reindex(index=RESIDUE_ORDER, columns=RECEPTORS)
        .to_numpy()
    )

    figure = plt.figure(figsize=(7.2, 6.75), constrained_layout=True)
    grid = figure.add_gridspec(2, 2, height_ratios=(1.05, 0.88))
    axes = [
        figure.add_subplot(grid[0, 0]),
        figure.add_subplot(grid[0, 1]),
        figure.add_subplot(grid[1, :]),
    ]

    displacement_map = mpl.colors.LinearSegmentedColormap.from_list(
        "displacement", ["#F3F4F6", "#A9D7C9", "#0072B2"]
    )
    image = axes[0].imshow(displacement, cmap=displacement_map, vmin=0, vmax=5, aspect="auto")
    annotate_heatmap(axes[0], displacement, lambda value: f"{value:.1f}", 3.1)
    style_heatmap(axes[0], "A", "Side-chain shift vs REP04 (Å)")
    colorbar = figure.colorbar(image, ax=axes[0], fraction=0.047, pad=0.025)
    colorbar.ax.tick_params(labelsize=6.5)

    contact_map = mpl.colors.LinearSegmentedColormap.from_list(
        "contact", ["#087A63", "#B7DED2", "#F3F4F6", "#F4A582", "#B2182B"]
    )
    image = axes[1].imshow(contacts, cmap=contact_map, vmin=2, vmax=9, aspect="auto")
    annotate_heatmap(axes[1], contacts, lambda value: f"{value:.1f}", 6.2)
    style_heatmap(axes[1], "B", "Ligand-residue minimum distance (Å)", show_ylabels=False)
    colorbar = figure.colorbar(image, ax=axes[1], fraction=0.047, pad=0.025)
    colorbar.ax.tick_params(labelsize=6.5)

    ax = axes[2]
    summary = summary.set_index("site_residue_group").reindex(RESIDUE_ORDER).reset_index()
    offsets = {
        "site_residue_02": (0, 0),
        "site_residue_07": (5, -11),
        "site_residue_03": (5, -7),
        "site_residue_04": (5, 5),
        "site_residue_01": (5, 5),
        "site_residue_05": (5, -10),
        "site_residue_06": (5, 4),
        "site_residue_08": (5, 4),
    }
    short_labels = {
        group: RESIDUE_LABELS[group].split(" homolog")[0].split(" (")[0]
        for group in RESIDUE_ORDER
    }
    for row in summary.itertuples(index=False):
        color = ROLE_COLORS.get(row.site_residue_group, COLORS["gray"])
        size = 28 + 5.0 * float(row.difference_priority_score)
        ax.scatter(
            row.max_sidechain_centroid_displacement_A,
            row.selected_pose_distance_range_A,
            s=size,
            color=color,
            alpha=0.88,
            edgecolor="white",
            linewidth=0.6,
            zorder=3,
        )
        if row.site_residue_group != "site_residue_02":
            ax.annotate(
                short_labels[row.site_residue_group],
                (
                    row.max_sidechain_centroid_displacement_A,
                    row.selected_pose_distance_range_A,
                ),
                xytext=offsets[row.site_residue_group],
                textcoords="offset points",
                fontsize=6.7,
                color=color,
                fontweight="bold" if row.site_residue_group in ROLE_COLORS else "normal",
            )
    ax.set_xlim(-0.15, 5.25)
    ax.set_ylim(-0.25, 8.65)
    ax.set_xlabel("Maximum side-chain shift (Å)")
    ax.set_ylabel("Selected-pose distance range (Å)")
    ax.set_title("Difference priority", loc="left", fontweight="bold", pad=8)
    ax.text(-0.055, 1.08, "C", transform=ax.transAxes, fontsize=12.5, fontweight="bold", va="top")
    ax.grid(color="#D1D5DB", linewidth=0.55, alpha=0.75)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.annotate(
        "Tyr D340 is the dominant\nstate-sensitive gate",
        xy=(4.83, 8.02),
        xytext=(3.15, 6.55),
        color=COLORS["gate"],
        fontsize=7.1,
        fontweight="bold",
        arrowprops={"arrowstyle": "-", "color": COLORS["gate"], "linewidth": 0.9},
    )

    figure.suptitle(
        "Residue-level shifts distinguish conserved anchoring from state-sensitive gating",
        fontsize=11.5,
        fontweight="bold",
    )
    figure.text(
        0.5,
        -0.005,
        "* REP01 selected pose is diagnostic only and is outlined in red.",
        ha="center",
        va="bottom",
        fontsize=7.0,
        color=COLORS["clash"],
    )
    save_figure(figure, "Figure6_pocket_residue_differences_v02")


def main() -> int:
    results = OUTPUT_ROOT / "results"
    metrics = pd.read_csv(results / "structure_panel_metrics_v02.tsv", sep="\t")
    mapping = pd.read_csv(results / "pocket_residue_homology_map_v02.tsv", sep="\t")
    summary = pd.read_csv(results / "pocket_residue_difference_summary_v02.tsv", sep="\t")
    make_structure_figure(metrics)
    make_residue_figure(mapping, summary)
    print("[PASS] Publication Figures 5 and 6 generated")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
