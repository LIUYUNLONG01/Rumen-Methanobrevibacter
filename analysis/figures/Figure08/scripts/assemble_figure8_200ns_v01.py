#!/usr/bin/env python3
"""Render the corrected 200-ns Figure 8 and its convergence Extended Data figure."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mbmcr-matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd


FIGURE_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
DATA = FIGURE_ROOT / "source_data/derived_200ns_v01"
RAW = FIGURE_ROOT / "source_data/aggregate_200ns_v01"
OUTPUTS = FIGURE_ROOT / "outputs"
MAIN_PANELS = OUTPUTS / "single_panels/Figure08_200ns_v01"
EXTENDED_PANELS = OUTPUTS / "single_panels/ExtendedData08_200ns_v01"
QA = FIGURE_ROOT / "QA"

MAIN_BASE = OUTPUTS / "Figure8_same_3NOP_cross_MCR_dynamics_200ns_v01"
EXTENDED_BASE = OUTPUTS / "ExtendedData8_MD_200ns_contacts_convergence_QA_v01"

RECEPTORS = [f"REP{i:02d}" for i in range(1, 7)]
POSES = ["HYDROXYL", "NITRATE"]
DISPLAY = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}
PROFILE_DISPLAY = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-bg MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}
RECEPTOR_COLORS = {
    "REP01": "#356FA3",
    "REP02": "#E8842D",
    "REP03": "#4E9855",
    "REP04": "#9B6A9B",
    "REP05": "#D9565B",
    "REP06": "#5BA6A2",
}
POSE_COLORS = {"HYDROXYL": "#1479B8", "NITRATE": "#D36A12"}
INK = "#23323A"
GRAY = "#66757D"
MID_GRAY = "#9AA7AD"
LIGHT = "#E1E7E9"
PALE = "#F4F6F7"
TEAL = "#0B7D70"
RED = "#B63845"
AMBER = "#D99A17"
PURPLE = "#7055A5"

OCCUPANCY_CMAP = LinearSegmentedColormap.from_list(
    "occupancy_high_contrast",
    [
        (0.00, "#F3F6F5"),
        (0.10, "#DCECE8"),
        (0.25, "#A8D7CE"),
        (0.50, "#4FAE9D"),
        (0.75, "#117C6F"),
        (1.00, "#00483F"),
    ],
    N=256,
)

METRICS = {
    "ligand_RMSD": {
        "column": "primary_20_200ns_ligand_RMSD_median_A",
        "label": r"Ligand RMSD ($\AA$)",
    },
    "target_O_Ni": {
        "column": "primary_20_200ns_target_O_Ni_median_A",
        "label": r"Registered O-Ni distance ($\AA$)",
    },
}


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.0,
            "axes.titlesize": 8.2,
            "axes.labelsize": 7.2,
            "axes.linewidth": 0.65,
            "xtick.labelsize": 6.3,
            "ytick.labelsize": 6.3,
            "legend.fontsize": 5.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "mbmcr-figure8-200ns-v01",
            "savefig.facecolor": "white",
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def relative(path: Path) -> str:
    return str(path.resolve().relative_to(REPO_ROOT.resolve()))


def load_tables() -> dict[str, pd.DataFrame]:
    files = {
        "series": "Figure8_time_series_source_data_200ns_v01.tsv",
        "trajectories": "Figure8_trajectory_level_source_data_200ns_v01.tsv",
        "cells": "Figure8_cell_level_source_data_200ns_v01.tsv",
        "effects": "Figure8_receptor_pose_effects_200ns_v01.tsv",
        "survival": "Figure8_pose_survival_source_data_200ns_v01.tsv",
        "tests": "Figure8_statistical_tests_200ns_v01.tsv",
        "homolog": "Figure8_homolog_contact_source_data_200ns_v01.tsv",
        "stability": "Figure8_window_stability_200ns_v01.tsv",
        "stability_summary": "Figure8_window_stability_summary_200ns_v01.tsv",
        "convergence": "Figure8_convergence_matrix_200ns_v01.tsv",
        "thresholds": "Figure8_threshold_sensitivity_200ns_v01.tsv",
    }
    tables = {key: pd.read_csv(DATA / filename, sep="\t") for key, filename in files.items()}
    tables["frames"] = pd.read_csv(
        RAW / "formal_MD_frame_metrics_50ps_200ns_v01.tsv", sep="\t"
    )
    return tables


def validate_tables(tables: dict[str, pd.DataFrame]) -> None:
    checks = {
        "series rows": len(tables["series"]) == 4800,
        "trajectory rows": len(tables["trajectories"]) == 36,
        "trajectory identities": tables["trajectories"]["run_id"].nunique() == 36,
        "cell rows": len(tables["cells"]) == 12,
        "effect rows": len(tables["effects"]) == 12,
        "survival rows": len(tables["survival"]) == 2412,
        "homolog rows": len(tables["homolog"]) == 96,
        "frame rows": len(tables["frames"]) == 144000,
        "F430 gates": bool(tables["trajectories"]["F430_trajectory_gate_pass"].all()),
        "no fully converged cells": int(tables["cells"]["cell_convergence_pass"].sum()) == 0,
        "corrected REP04 label": set(
            tables["cells"].loc[tables["cells"]["receptor_id"].eq("REP04"), "display_label"]
        )
        == {DISPLAY["REP04"]},
    }
    failures = [name for name, passed in checks.items() if not passed]
    if failures:
        raise AssertionError(f"Figure 8 source-data QA failed: {failures}")


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.13, y: float = 1.10) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=10.4,
        fontweight="bold",
        color="black",
        ha="left",
        va="top",
        clip_on=False,
    )


def clean_axis(ax: plt.Axes, grid_axis: str = "both") -> None:
    ax.grid(axis=grid_axis, color=LIGHT, linewidth=0.48, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#819096")
    ax.tick_params(width=0.65, length=3, color="#819096")


def receptor_legend() -> list[Line2D]:
    return [
        Line2D(
            [0],
            [0],
            color=RECEPTOR_COLORS[receptor],
            lw=1.9,
            label=f"{receptor} {DISPLAY[receptor]}",
        )
        for receptor in RECEPTORS
    ]


def test_label(tests: pd.DataFrame, metric: str) -> str:
    row = tests[
        tests["test_family"].eq("receptor_associated_omnibus_controlling_pose")
        & tests["metric"].eq(metric)
    ].iloc[0]
    return f"receptor-associated P={float(row['permutation_p']):.2g}; q={float(row['BH_FDR_q_within_family']):.2g}"


def draw_time_series(
    ax: plt.Axes,
    series: pd.DataFrame,
    pose: str,
    metric: str,
    ylabel: str,
    letter: str,
) -> None:
    subset = series[series["pose_id"].eq(pose) & series["metric"].eq(metric)]
    for receptor in RECEPTORS:
        group = subset[subset["receptor_id"].eq(receptor)].sort_values("time_bin_ns")
        x = group["time_bin_ns"].to_numpy(dtype=float)
        ax.fill_between(
            x,
            group["minimum"].to_numpy(dtype=float),
            group["maximum"].to_numpy(dtype=float),
            color=RECEPTOR_COLORS[receptor],
            alpha=0.085,
            linewidth=0,
            zorder=1,
        )
        ax.plot(
            x,
            group["mean"],
            color=RECEPTOR_COLORS[receptor],
            linewidth=1.0,
            zorder=2,
        )
    ax.axvline(20, color="#87969D", linestyle=(0, (4, 3)), linewidth=0.75)
    ax.axvline(100, color="#AAB4B8", linestyle=(0, (1.5, 2.5)), linewidth=0.7)
    ax.text(
        21.5,
        0.96,
        "primary window",
        transform=ax.get_xaxis_transform(),
        fontsize=4.7,
        color=GRAY,
        va="top",
    )
    ax.text(
        102,
        0.96,
        "extension",
        transform=ax.get_xaxis_transform(),
        fontsize=4.7,
        color=GRAY,
        va="top",
    )
    ax.set_xlim(0, 200)
    ax.set_ylim(bottom=0)
    if pose == "NITRATE":
        ax.set_yscale("symlog", linthresh=10.0, linscale=0.8, base=10)
        maximum = float(subset["maximum"].max())
        ticks = [0, 5, 10, 20, 50, 100]
        if maximum >= 150:
            ticks.append(150)
        ax.set_yticks(ticks)
        ax.yaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
        ax.text(
            0.985,
            0.08,
            "symlog; linear 0-10 A",
            transform=ax.transAxes,
            fontsize=4.6,
            color=GRAY,
            ha="right",
        )
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(ylabel)
    title = "Hydroxyl-toward-Ni" if pose == "HYDROXYL" else "Nitrate-toward-Ni"
    ax.set_title(title, loc="left", fontweight="bold", color=INK, pad=5)
    panel_tag(ax, letter, x=-0.16, y=1.12)
    clean_axis(ax)


def draw_metric_profile(
    ax: plt.Axes,
    trajectories: pd.DataFrame,
    tests: pd.DataFrame,
    metric: str,
    letter: str,
    show_display: bool,
) -> None:
    column = METRICS[metric]["column"]
    pose_offsets = {"HYDROXYL": -0.14, "NITRATE": 0.14}
    jitter = np.array([-0.052, 0.0, 0.052])
    for row_index, receptor in enumerate(RECEPTORS):
        for pose in POSES:
            values = (
                trajectories[
                    trajectories["receptor_id"].eq(receptor)
                    & trajectories["pose_id"].eq(pose)
                ]
                .sort_values("replicate")[column]
                .to_numpy(dtype=float)
            )
            yy = row_index + pose_offsets[pose] + jitter
            ax.scatter(
                values,
                yy,
                s=17,
                color=POSE_COLORS[pose],
                alpha=0.72,
                edgecolor="white",
                linewidth=0.35,
                zorder=3,
            )
            mean = values.mean()
            sd = values.std(ddof=1)
            ax.errorbar(
                mean,
                row_index + pose_offsets[pose],
                xerr=sd,
                fmt="D",
                markersize=3.4,
                color=POSE_COLORS[pose],
                markeredgecolor=INK,
                markeredgewidth=0.35,
                capsize=2.0,
                elinewidth=0.85,
                zorder=4,
            )
    labels = [f"{r}\n{PROFILE_DISPLAY[r]}" for r in RECEPTORS] if show_display else RECEPTORS
    ax.set_yticks(range(6), labels)
    ax.invert_yaxis()
    ax.set_xscale("symlog", linthresh=10.0, linscale=0.8, base=10)
    ax.set_xlim(0, 120)
    ax.set_xticks([0, 2, 5, 10, 20, 50, 100])
    ax.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.set_xlabel(METRICS[metric]["label"])
    ax.set_title("20-200 ns trajectory medians", loc="left", fontweight="bold", color=INK, pad=6)
    ax.text(
        0.99,
        1.015,
        test_label(tests, metric),
        transform=ax.transAxes,
        fontsize=4.9,
        color=GRAY,
        ha="right",
        va="bottom",
    )
    ax.text(
        0.99,
        0.03,
        "symlog; linear 0-10 A",
        transform=ax.transAxes,
        fontsize=4.5,
        color=GRAY,
        ha="right",
    )
    panel_tag(ax, letter)
    ax.grid(axis="x", color=LIGHT, linewidth=0.5, zorder=0)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    if show_display:
        ax.tick_params(axis="y", labelsize=5.8)
    if metric == "ligand_RMSD":
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=POSE_COLORS[pose],
                markeredgecolor="none",
                markersize=4.6,
                label="Hydroxyl" if pose == "HYDROXYL" else "Nitrate",
            )
            for pose in POSES
        ]
        ax.legend(handles=handles, frameon=False, loc="lower right", handletextpad=0.25)


def occupancy_matrix(effects: pd.DataFrame, metric: str) -> np.ndarray:
    return np.asarray(
        [
            [
                effects.loc[
                    effects["receptor_id"].eq(receptor) & effects["pose_id"].eq(pose),
                    f"{metric}_mean",
                ].iloc[0]
                for pose in POSES
            ]
            for receptor in RECEPTORS
        ]
    )


def draw_occupancy(
    ax: plt.Axes,
    effects: pd.DataFrame,
    tests: pd.DataFrame,
    metric: str,
    title: str,
    letter: str,
    show_ylabels: bool,
) -> mpl.image.AxesImage:
    matrix = occupancy_matrix(effects, metric)
    image = ax.imshow(
        matrix,
        vmin=0,
        vmax=1,
        cmap=OCCUPANCY_CMAP,
        aspect="auto",
        interpolation="nearest",
    )
    for row in range(6):
        for column in range(2):
            value = float(matrix[row, column])
            ax.text(
                column,
                row,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=6.2,
                fontweight="bold",
                color="white" if value >= 0.52 else INK,
            )
    ax.set_xticks([0, 1], ["Hydroxyl\ntoward Ni", "Nitrate\ntoward Ni"])
    ax.set_yticks(range(6), RECEPTORS if show_ylabels else [""] * 6)
    ax.set_xticks(np.arange(-0.5, 2, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 6, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.9)
    ax.tick_params(which="both", length=0)
    ax.set_title(title, loc="left", fontweight="bold", color=INK, pad=6)
    ax.text(
        0.99,
        1.015,
        test_label(tests, metric),
        transform=ax.transAxes,
        fontsize=4.9,
        color=GRAY,
        ha="right",
        va="bottom",
    )
    panel_tag(ax, letter)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return image


def draw_survival(ax: plt.Axes, survival: pd.DataFrame, pose: str, letter: str | None) -> None:
    if letter:
        panel_tag(ax, letter, -0.15, 1.12)
    for receptor in RECEPTORS:
        group = survival[
            survival["receptor_id"].eq(receptor) & survival["pose_id"].eq(pose)
        ]
        ax.step(
            group["time_ns"],
            group["initialized_pose_survival_fraction_among_completed"],
            where="post",
            lw=1.2,
            color=RECEPTOR_COLORS[receptor],
            label=receptor,
        )
    ax.axvline(100, color="#AAB4B8", linestyle=(0, (1.5, 2.5)), linewidth=0.7)
    ax.set_xlim(0, 200)
    ax.set_ylim(-0.03, 1.05)
    ax.set_yticks([0, 1 / 3, 2 / 3, 1], ["0", "1/3", "2/3", "1"])
    ax.set_xlabel("Time (ns)")
    title = "Hydroxyl-toward-Ni start" if pose == "HYDROXYL" else "Nitrate-toward-Ni start"
    ax.set_title(title, loc="left", fontweight="bold", color=INK, pad=6)
    clean_axis(ax)


def save_figure(fig: plt.Figure, base: Path) -> list[Path]:
    paths: list[Path] = []
    for suffix in (".png", ".pdf", ".svg", ".tiff"):
        path = base.with_suffix(suffix)
        kwargs: dict[str, object] = {}
        if suffix in {".png", ".tiff"}:
            kwargs["dpi"] = 600
        if suffix == ".pdf":
            kwargs["metadata"] = {
                "Creator": "Rumen-Methanobrevibacter Figure 8 workflow",
                "CreationDate": None,
                "ModDate": None,
            }
        if suffix == ".svg":
            kwargs["metadata"] = {
                "Creator": "Rumen-Methanobrevibacter Figure 8 workflow",
                "Date": None,
            }
        if suffix == ".tiff":
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(path, **kwargs)
        if suffix == ".svg":
            lines = path.read_text(encoding="utf-8").splitlines()
            path.write_text(
                "\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8"
            )
        paths.append(path)
    return paths


def export_panel(fig: plt.Figure, axes: list[plt.Axes], base: Path) -> list[Path]:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [axis.get_tightbbox(renderer) for axis in axes]
    bbox = Bbox.union(boxes).expanded(1.07, 1.10)
    bbox_inches = bbox.transformed(fig.dpi_scale_trans.inverted())
    paths = []
    for suffix in (".png", ".pdf"):
        path = base.with_suffix(suffix)
        kwargs: dict[str, object] = {
            "bbox_inches": bbox_inches,
            "dpi": 600 if suffix == ".png" else None,
        }
        if suffix == ".pdf":
            kwargs["metadata"] = {
                "Creator": "Rumen-Methanobrevibacter Figure 8 workflow",
                "CreationDate": None,
                "ModDate": None,
            }
        fig.savefig(path, **kwargs)
        paths.append(path)
    return paths


def draw_main_figure(tables: dict[str, pd.DataFrame]) -> list[Path]:
    series = tables["series"]
    trajectories = tables["trajectories"]
    tests = tables["tests"]
    effects = tables["effects"]
    survival = tables["survival"]

    fig = plt.figure(figsize=(7.2, 9.95), facecolor="white")
    fig.text(
        0.065,
        0.982,
        "Receptor- and pose-dependent 3-NOP dynamics across six MCR structures",
        fontsize=10.5,
        fontweight="bold",
        color=INK,
        va="top",
    )
    fig.text(
        0.065,
        0.955,
        "Corrected 36-trajectory, 200-ns release; the dynamic receptor ranking remains unconverged",
        fontsize=6.6,
        color=GRAY,
        va="top",
    )
    fig.legend(
        handles=receptor_legend(),
        frameon=False,
        ncol=3,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.925),
        columnspacing=0.9,
        handlelength=1.6,
        fontsize=5.7,
    )
    grid = fig.add_gridspec(
        5,
        2,
        left=0.13,
        right=0.965,
        bottom=0.075,
        top=0.875,
        height_ratios=[1.0, 1.0, 1.15, 0.90, 1.0],
        hspace=0.62,
        wspace=0.38,
    )

    axes: dict[str, list[plt.Axes]] = {}
    a = fig.add_subplot(grid[0, 0])
    b = fig.add_subplot(grid[0, 1])
    c = fig.add_subplot(grid[1, 0])
    d = fig.add_subplot(grid[1, 1])
    draw_time_series(a, series, "HYDROXYL", "ligand_RMSD", r"Ligand RMSD ($\AA$)", "a")
    draw_time_series(b, series, "NITRATE", "ligand_RMSD", r"Ligand RMSD ($\AA$)", "b")
    draw_time_series(c, series, "HYDROXYL", "target_O_Ni", r"Target O-Ni ($\AA$)", "c")
    draw_time_series(d, series, "NITRATE", "target_O_Ni", r"Target O-Ni ($\AA$)", "d")
    axes.update({"a": [a], "b": [b], "c": [c], "d": [d]})

    e = fig.add_subplot(grid[2, 0])
    f = fig.add_subplot(grid[2, 1])
    draw_metric_profile(e, trajectories, tests, "ligand_RMSD", "e", True)
    draw_metric_profile(f, trajectories, tests, "target_O_Ni", "f", False)
    axes.update({"e": [e], "f": [f]})

    g = fig.add_subplot(grid[3, 0])
    h = fig.add_subplot(grid[3, 1])
    heat = draw_occupancy(g, effects, tests, "pose_retained", "Initialized-pose occupancy", "g", True)
    draw_occupancy(h, effects, tests, "pre_reactive", "Pre-reactive O-Ni geometry", "h", False)
    g_position = g.get_position()
    h_position = h.get_position()
    colorbar_width = 0.008
    colorbar_x = (g_position.x1 + h_position.x0 - colorbar_width) / 2
    colorbar_ax = fig.add_axes(
        [
            colorbar_x,
            g_position.y0 + 0.05 * g_position.height,
            colorbar_width,
            0.90 * g_position.height,
        ]
    )
    colorbar = fig.colorbar(
        heat,
        cax=colorbar_ax,
        orientation="vertical",
        ticks=[0, 0.25, 0.50, 0.75, 1.00],
    )
    colorbar.set_label("Occupancy", fontsize=4.9, labelpad=2.0)
    colorbar.ax.tick_params(labelsize=4.6, length=2.0, width=0.5, pad=1.5)
    colorbar.outline.set_linewidth(0.5)
    axes.update({"g": [g], "h": [h]})

    survival_grid = grid[4, :].subgridspec(1, 2, wspace=0.30)
    i_left = fig.add_subplot(survival_grid[0, 0])
    i_right = fig.add_subplot(survival_grid[0, 1], sharey=i_left)
    draw_survival(i_left, survival, "HYDROXYL", "i")
    draw_survival(i_right, survival, "NITRATE", None)
    i_left.set_ylabel("Initialized-pose survival")
    plt.setp(i_right.get_yticklabels(), visible=False)
    i_right.legend(
        handles=[
            Line2D([0], [0], color=RECEPTOR_COLORS[r], lw=1.7, label=r) for r in RECEPTORS
        ],
        frameon=False,
        ncol=2,
        loc="upper right",
        columnspacing=0.75,
        handlelength=1.5,
    )
    axes["i"] = [i_left, i_right]

    fig.text(
        0.13,
        0.037,
        "Lines are means of 1-ns trajectory medians; ribbons span three independent trajectories. Points are trajectories; diamonds are mean +/- SD.",
        fontsize=5.15,
        color=GRAY,
        va="bottom",
    )
    fig.text(
        0.13,
        0.019,
        "36 x 200 ns (7.2 microseconds), 144,000 aligned frames; F430 36/36 pass; within-trajectory 26/36 pass; all convergence gates 0/12 cells.",
        fontsize=5.15,
        color=GRAY,
        va="bottom",
    )

    paths = save_figure(fig, MAIN_BASE)
    MAIN_PANELS.mkdir(parents=True, exist_ok=True)
    for letter, panel_axes in axes.items():
        colorbar_visible = colorbar_ax.get_visible()
        if letter in {"g", "h"}:
            colorbar_ax.set_visible(False)
        if letter == "h":
            h.set_yticks(range(6), RECEPTORS)
        paths.extend(export_panel(fig, panel_axes, MAIN_PANELS / f"Figure8{letter}_200ns_v01"))
        if letter == "h":
            h.set_yticks(range(6), [""] * 6)
        colorbar_ax.set_visible(colorbar_visible)
    plt.close(fig)
    return paths


def draw_stability(
    ax: plt.Axes,
    stability: pd.DataFrame,
    summary: pd.DataFrame,
    metric: str,
    letter: str,
    title: str,
    axis_label: str,
) -> None:
    data = stability[stability["metric"].eq(metric)]
    for receptor in RECEPTORS:
        for pose, marker in (("HYDROXYL", "o"), ("NITRATE", "s")):
            row = data[
                data["receptor_id"].eq(receptor) & data["pose_id"].eq(pose)
            ].iloc[0]
            ax.scatter(
                row["original_20_100ns_mean"],
                row["extension_100_200ns_mean"],
                s=29,
                marker=marker,
                color=RECEPTOR_COLORS[receptor],
                edgecolor="white",
                linewidth=0.45,
                zorder=3,
            )
    upper = max(
        float(data["original_20_100ns_mean"].max()),
        float(data["extension_100_200ns_mean"].max()),
    )
    if metric in {"ligand_RMSD", "target_O_Ni"}:
        ax.set_xscale("symlog", linthresh=10.0, linscale=0.8, base=10)
        ax.set_yscale("symlog", linthresh=10.0, linscale=0.8, base=10)
        ticks = [0, 2, 5, 10, 20, 50, 100]
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
        ax.yaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
        limit = max(12.0, upper * 1.12)
    else:
        limit = 1.02
    ax.plot([0, limit], [0, limit], color=MID_GRAY, linestyle=(0, (3, 3)), linewidth=0.75)
    ax.set_xlim(0, limit)
    ax.set_ylim(0, limit)
    ax.set_xlabel(f"20-100 ns {axis_label}")
    ax.set_ylabel(f"100-200 ns {axis_label}")
    row = summary[summary["metric"].eq(metric)].iloc[0]
    ax.text(
        0.04,
        0.94,
        f"Spearman rho={row['spearman_rho']:.2f}\nmedian rank shift={row['median_absolute_rank_shift']:.1f}",
        transform=ax.transAxes,
        fontsize=5.2,
        color=INK,
        va="top",
    )
    ax.set_title(title, loc="left", fontweight="bold", color=INK, pad=5)
    panel_tag(ax, letter, -0.18, 1.12)
    clean_axis(ax)


def draw_convergence(
    ax: plt.Axes, convergence: pd.DataFrame, letter: str
) -> mpl.image.AxesImage:
    matrix = np.zeros((6, 2))
    between = np.zeros((6, 2), dtype=bool)
    for row, receptor in enumerate(RECEPTORS):
        for column, pose in enumerate(POSES):
            record = convergence[
                convergence["receptor_id"].eq(receptor) & convergence["pose_id"].eq(pose)
            ].iloc[0]
            matrix[row, column] = record["within_trajectory_pass_count"]
            between[row, column] = bool(record["between_replicate_pass"])
    cmap = LinearSegmentedColormap.from_list(
        "convergence", ["#F3D3D0", "#F2C56D", "#78B2A3", "#087A70"]
    )
    image = ax.imshow(matrix, vmin=0, vmax=3, cmap=cmap, aspect="auto")
    for row in range(6):
        for column in range(2):
            suffix = "*" if between[row, column] else ""
            value = int(matrix[row, column])
            ax.text(
                column,
                row,
                f"{value}/3{suffix}",
                ha="center",
                va="center",
                fontsize=6.7,
                fontweight="bold",
                color="white" if value == 3 else INK,
            )
    ax.set_xticks([0, 1], ["Hydroxyl", "Nitrate"])
    ax.set_yticks(range(6), RECEPTORS)
    ax.tick_params(length=0)
    ax.set_title("Convergence audit", loc="left", fontweight="bold", color=INK, pad=6)
    ax.text(
        0.0,
        -0.17,
        "passing trajectories; * between-replicate gate passed",
        transform=ax.transAxes,
        fontsize=5.0,
        color=GRAY,
    )
    panel_tag(ax, letter, -0.16, 1.12)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return image


def contact_matrix(homolog: pd.DataFrame, pose: str) -> tuple[np.ndarray, list[str]]:
    data = homolog.copy()
    data["site_group"] = data["homology_label"].str.split("|").str[0]
    data["label"] = data["homology_label"].str.split("|").str[1]
    order = [f"site_residue_{index:02d}" for index in range(1, 9)]
    pivot = data[data["pose_id"].eq(pose)].pivot(
        index="site_group", columns="receptor_id", values="contact_4A_replicate_mean_occupancy"
    )
    labels = (
        data[data["receptor_id"].eq("REP04")]
        .drop_duplicates("site_group")
        .set_index("site_group")
        .reindex(order)["label"]
        .str.title()
        .tolist()
    )
    return pivot.reindex(index=order, columns=RECEPTORS).to_numpy(), labels


def draw_contacts(
    ax: plt.Axes, homolog: pd.DataFrame, pose: str, letter: str
) -> mpl.image.AxesImage:
    matrix, labels = contact_matrix(homolog, pose)
    image = ax.imshow(matrix, vmin=0, vmax=1, cmap="magma", aspect="auto")
    for row in range(8):
        for column in range(6):
            value = float(matrix[row, column])
            ax.text(
                column,
                row,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=4.6,
                color="white" if value < 0.35 or value > 0.72 else INK,
            )
    ax.set_xticks(range(6), RECEPTORS, rotation=45, ha="right")
    ax.set_yticks(range(8), labels)
    ax.tick_params(length=0)
    title = "Hydroxyl-toward-Ni" if pose == "HYDROXYL" else "Nitrate-toward-Ni"
    ax.set_title(f"{title} | homologous 4-A contacts", loc="left", fontweight="bold", color=INK, pad=5)
    panel_tag(ax, letter, -0.18, 1.11)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return image


def draw_f430(ax: plt.Axes, frames: pd.DataFrame, letter: str) -> None:
    f430_columns = [
        f"site{site}_{label}_Ni_N{nitrogen}_A"
        for site, label in ((1, "H700"), (2, "I800"))
        for nitrogen in (1, 2, 3, 6)
    ]
    long = frames[["time_ns", *f430_columns]].melt("time_ns", value_name="distance")
    binned = (
        long.assign(time_bin_ns=np.ceil(long["time_ns"]).astype(int))
        .groupby("time_bin_ns")["distance"]
        .agg(median="median", minimum="min", maximum="max")
    )
    ax.fill_between(
        binned.index,
        binned["minimum"],
        binned["maximum"],
        color="#88C2B0",
        alpha=0.42,
        linewidth=0,
    )
    ax.plot(binned.index, binned["median"], color=TEAL, lw=1.15)
    ax.axhline(1.75, color=RED, linestyle="--", lw=0.7)
    ax.axhline(2.35, color=RED, linestyle="--", lw=0.7)
    ax.axvline(100, color="#AAB4B8", linestyle=(0, (1.5, 2.5)), linewidth=0.7)
    ax.set_xlim(0, 200)
    ax.set_ylim(1.70, 2.40)
    ax.set_xlabel("Time (ns)")
    ax.set_ylabel(r"Ni-N distance ($\AA$)")
    ax.set_title("Dual-F430 coordination QA", loc="left", fontweight="bold", color=INK, pad=5)
    ax.text(
        0.02,
        0.06,
        "36/36 pass | global 1.946-2.204 A",
        transform=ax.transAxes,
        fontsize=5.4,
        color=INK,
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.5},
    )
    panel_tag(ax, letter, -0.16, 1.11)
    clean_axis(ax)


def draw_between_gate_profile(ax: plt.Axes, cells: pd.DataFrame, letter: str) -> None:
    order = [(receptor, pose) for receptor in RECEPTORS for pose in POSES]
    y = np.arange(len(order))
    fields = [
        ("final_half_ligand_RMSD_replicate_median_range_A", 2.0, "RMSD range / 2 A", "#3B7AAE"),
        ("final_half_target_O_Ni_replicate_median_range_A", 2.0, "O-Ni range / 2 A", PURPLE),
        ("final_half_pose_occupancy_replicate_range", 0.35, "occupancy range / 0.35", AMBER),
    ]
    offsets = [-0.18, 0.0, 0.18]
    for offset, (field, threshold, label, color) in zip(offsets, fields):
        values = []
        for receptor, pose in order:
            row = cells[
                cells["receptor_id"].eq(receptor) & cells["pose_id"].eq(pose)
            ].iloc[0]
            values.append(float(row[field]) / threshold)
        ax.scatter(values, y + offset, s=17, color=color, label=label, zorder=3)
    ax.axvline(1.0, color=RED, linestyle=(0, (4, 3)), linewidth=0.8)
    ax.set_xscale("symlog", linthresh=1.0, linscale=0.8, base=10)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 0.5, 1, 2, 5, 10, 50, 100])
    ax.xaxis.set_major_formatter(mpl.ticker.ScalarFormatter())
    labels = [f"{receptor} {'OH' if pose == 'HYDROXYL' else 'NO3'}" for receptor, pose in order]
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("Observed replicate range / registered threshold")
    ax.set_title("Final-half between-replicate gates", loc="left", fontweight="bold", color=INK, pad=5)
    ax.legend(frameon=False, loc="lower right", fontsize=4.8, handletextpad=0.25)
    panel_tag(ax, letter, -0.18, 1.11)
    ax.grid(axis="x", color=LIGHT, linewidth=0.48)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)


def draw_extended_figure(tables: dict[str, pd.DataFrame]) -> list[Path]:
    fig = plt.figure(figsize=(7.2, 9.55), facecolor="white")
    fig.text(
        0.065,
        0.982,
        "Window stability, homologous contacts and convergence quality control",
        fontsize=10.8,
        fontweight="bold",
        color=INK,
        va="top",
    )
    fig.text(
        0.065,
        0.955,
        "All diagnostics use the corrected 36 x 200-ns whole/unwrapped/aligned release",
        fontsize=6.5,
        color=GRAY,
        va="top",
    )

    grid = fig.add_gridspec(
        4,
        6,
        left=0.10,
        right=0.965,
        bottom=0.072,
        top=0.91,
        height_ratios=[0.95, 1.05, 1.25, 1.05],
        hspace=0.58,
        wspace=0.80,
    )
    axes: dict[str, list[plt.Axes]] = {}

    a = fig.add_subplot(grid[0, 0:2])
    b = fig.add_subplot(grid[0, 2:4])
    c = fig.add_subplot(grid[0, 4:6])
    draw_stability(a, tables["stability"], tables["stability_summary"], "ligand_RMSD", "a", "Ligand RMSD stability", r"median ($\AA$)")
    draw_stability(b, tables["stability"], tables["stability_summary"], "target_O_Ni", "b", "O-Ni stability", r"median ($\AA$)")
    draw_stability(c, tables["stability"], tables["stability_summary"], "pose_retained", "c", "Pose-occupancy stability", "occupancy")
    axes.update({"a": [a], "b": [b], "c": [c]})

    d = fig.add_subplot(grid[1, 0:3])
    e = fig.add_subplot(grid[1, 3:6])
    draw_convergence(d, tables["convergence"], "d")
    draw_between_gate_profile(e, tables["cells"], "e")
    axes.update({"d": [d], "e": [e]})

    f = fig.add_subplot(grid[2, 0:3])
    g = fig.add_subplot(grid[2, 3:6])
    contact_image = draw_contacts(f, tables["homolog"], "HYDROXYL", "f")
    draw_contacts(g, tables["homolog"], "NITRATE", "g")
    colorbar = fig.colorbar(
        contact_image,
        ax=[f, g],
        orientation="horizontal",
        fraction=0.047,
        pad=0.17,
        aspect=48,
    )
    colorbar.set_label("20-200 ns 4-A contact occupancy", fontsize=5.5)
    colorbar.ax.tick_params(labelsize=5.1, length=2)
    axes.update({"f": [f], "g": [g]})

    h = fig.add_subplot(grid[3, 0:3])
    draw_f430(h, tables["frames"], "h")
    axes["h"] = [h]
    note = fig.add_subplot(grid[3, 3:6])
    note.axis("off")
    note.text(
        0.0,
        0.98,
        "Interpretation boundary",
        fontsize=8.2,
        fontweight="bold",
        color=INK,
        va="top",
    )
    note.text(
        0.0,
        0.78,
        "26/36 trajectories passed the 160-180 vs 180-200 ns within-trajectory gate.\n"
        "Only REP05 hydroxyl passed the final-half between-replicate gate, but one of\n"
        "its three trajectories failed the within-trajectory gate. Consequently, 0/12\n"
        "receptor-pose cells passed all registered convergence criteria.",
        fontsize=6.0,
        color=INK,
        va="top",
        linespacing=1.45,
    )
    note.text(
        0.0,
        0.25,
        "These simulations support comparisons of initialized-pose accommodation and\n"
        "survival. They do not estimate affinity, physical off-rates, redox chemistry,\n"
        "bond cleavage or in vivo efficacy.",
        fontsize=5.7,
        color=GRAY,
        va="top",
        linespacing=1.35,
    )

    fig.text(
        0.10,
        0.018,
        "Window plots compare cell means from 20-100 and 100-200 ns; circles denote hydroxyl starts and squares nitrate starts. Contact labels use corrected REP04 homolog numbering.",
        fontsize=5.0,
        color=GRAY,
        va="bottom",
    )

    paths = save_figure(fig, EXTENDED_BASE)
    EXTENDED_PANELS.mkdir(parents=True, exist_ok=True)
    for letter, panel_axes in axes.items():
        paths.extend(
            export_panel(fig, panel_axes, EXTENDED_PANELS / f"ExtendedData8{letter}_200ns_v01")
        )
    plt.close(fig)
    return paths


def write_manifest(paths: list[Path]) -> None:
    rows = []
    for path in sorted(set(paths)):
        if path.is_file():
            rows.append(
                {
                    "artifact": relative(path),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                }
            )
    pd.DataFrame(rows).to_csv(
        QA / "Figure8_200ns_render_manifest_v01.tsv", sep="\t", index=False
    )


def main() -> None:
    configure_style()
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    MAIN_PANELS.mkdir(parents=True, exist_ok=True)
    EXTENDED_PANELS.mkdir(parents=True, exist_ok=True)
    QA.mkdir(parents=True, exist_ok=True)
    tables = load_tables()
    validate_tables(tables)
    paths = draw_main_figure(tables)
    paths.extend(draw_extended_figure(tables))
    write_manifest(paths)
    print(
        json.dumps(
            {
                "status": "PASS",
                "main_figure": relative(MAIN_BASE.with_suffix(".pdf")),
                "extended_figure": relative(EXTENDED_BASE.with_suffix(".pdf")),
                "rendered_artifacts": len(paths),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
