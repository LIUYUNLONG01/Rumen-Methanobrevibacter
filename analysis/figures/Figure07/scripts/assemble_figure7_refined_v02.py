#!/usr/bin/env python3
"""Build the publication-ready Figure 7 from frozen v02 source data."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "source_data"
STRUCTURES = ROOT / "structure_panels"
OUTPUTS = ROOT / "outputs"
PANELS = OUTPUTS / "panels"
QA = ROOT / "QA"

RECEPTOR_ORDER = [f"REP0{i}" for i in range(1, 7)]
POSE_ORDER = ["hydroxyl_toward_Ni", "nitrate_toward_Ni"]

DARK = "#26343B"
MID = "#64747C"
LIGHT_TEXT = "#849198"
GRID = "#E2E8EA"
PALE = "#F4F6F6"
GREEN = "#008A65"
TEAL = "#238E83"
BLUE = "#1877B6"
RED = "#C9233B"
AMBER = "#D99000"
PURPLE = "#73539A"
SLATE = "#586D78"

RECEPTOR_COLORS = {
    "REP01": RED,
    "REP02": SLATE,
    "REP03": AMBER,
    "REP04": GREEN,
    "REP05": TEAL,
    "REP06": BLUE,
}

SHORT_LABELS = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}

HEATMAP_LABELS = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}

STATUS = {
    "REP01": ("DIAGNOSTIC", RED),
    "REP02": ("SUPPORTED", GREEN),
    "REP03": ("LIMITED", AMBER),
    "REP04": ("SUPPORTED", GREEN),
    "REP05": ("SUPPORTED", GREEN),
    "REP06": ("SUPPORTED", GREEN),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_inputs() -> dict[str, pd.DataFrame]:
    names = {
        "family": "receptor_family_summary_v02.tsv",
        "integrated": "integrated_access_accommodation_summary_v02.tsv",
        "homology": "pocket_residue_homology_map_v02.tsv",
        "differences": "pocket_residue_difference_summary_v02.tsv",
        "metrics": "structure_panel_metrics_v02.tsv",
        "all_refined": "all_refined_pose_metrics_v02.tsv",
    }
    return {key: pd.read_csv(DATA / filename, sep="\t") for key, filename in names.items()}


def validate_inputs(tables: dict[str, pd.DataFrame]) -> list[dict[str, object]]:
    family = tables["family"]
    integrated = tables["integrated"]
    homology = tables["homology"]
    differences = tables["differences"]
    metrics = tables["metrics"]
    all_refined = tables["all_refined"]

    checks: list[tuple[str, object, object]] = [
        ("completed_local_refinements", len(all_refined), 192),
        ("receptor_pose_family_rows", len(family), 12),
        ("integrated_receptor_rows", len(integrated), 6),
        ("structure_metric_rows", len(metrics), 6),
        ("homology_map_rows", len(homology), 48),
        ("pocket_difference_rows", len(differences), 8),
        ("strict_dual_score_total", int(family["strict_consensus_count"].sum()), 14),
        ("starting_conformer_total", int(family["conformer_count"].sum()), 48),
    ]

    observed_ids = set(integrated["receptor_id"])
    checks.append(("receptor_id_set", ",".join(sorted(observed_ids)), ",".join(RECEPTOR_ORDER)))

    matrix = (
        family.pivot(index="receptor_id", columns="pose_family", values="strict_consensus_count")
        .reindex(index=RECEPTOR_ORDER, columns=POSE_ORDER)
        .astype(int)
    )
    totals_from_matrix = matrix.sum(axis=1)
    totals_reported = (
        integrated.set_index("receptor_id")
        .reindex(RECEPTOR_ORDER)["strict_consensus_count_of_8"]
        .astype(int)
    )
    checks.append(
        (
            "family_counts_match_integrated_totals",
            bool(np.array_equal(totals_from_matrix.to_numpy(), totals_reported.to_numpy())),
            True,
        )
    )
    checks.append(("formal_total_vector", ",".join(map(str, totals_reported.tolist())), "0,2,1,5,2,4"))
    checks.append(
        (
            "REP01_is_geometry_only",
            integrated.set_index("receptor_id").loc["REP01", "refinement_status"],
            "GEOMETRY_ONLY_NO_DUAL_SCORE_SUPPORT",
        )
    )
    checks.append(
        (
            "REP06_closed_at_probe_1A",
            int(
                integrated.set_index("receptor_id").loc[
                    "REP06", "conditions_open_at_probe1_0A_consensus"
                ]
            ),
            0,
        )
    )

    rows = []
    for metric, observed, expected in checks:
        passed = observed == expected
        rows.append(
            {
                "check": metric,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if passed else "FAIL",
            }
        )
    failed = [row for row in rows if row["status"] != "PASS"]
    if failed:
        raise ValueError(f"Source-data QA failed: {failed}")
    return rows


def configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.5,
            "axes.titlesize": 9.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 7.8,
            "axes.linewidth": 0.7,
            "xtick.labelsize": 7.0,
            "ytick.labelsize": 7.0,
            "legend.fontsize": 6.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.facecolor": "white",
        }
    )


def clean_axis(ax: plt.Axes, grid_axis: str = "both") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#7B898F")
    ax.tick_params(colors="#46555C", width=0.65, length=3)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.55, zorder=0)


def panel_heading(
    ax: plt.Axes,
    letter: str,
    title: str,
    subtitle: str | None = None,
    letter_x: float = -0.16,
) -> None:
    ax.text(
        letter_x,
        1.10,
        letter,
        transform=ax.transAxes,
        fontsize=12.2,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="black",
        clip_on=False,
    )
    ax.set_title(title, loc="left", pad=14, color="black")
    if subtitle:
        ax.text(
            0.0,
            1.015,
            subtitle,
            transform=ax.transAxes,
            fontsize=6.3,
            color=MID,
            ha="left",
            va="bottom",
            clip_on=False,
        )


def shared_crop_images(paths: list[Path], pad: int = 35) -> tuple[dict[str, Image.Image], tuple[int, int, int, int]]:
    images = [Image.open(path).convert("RGB") for path in paths]
    dimensions = {image.size for image in images}
    if len(dimensions) != 1:
        raise ValueError(f"Structure panels do not share dimensions: {dimensions}")

    boxes: list[tuple[int, int, int, int]] = []
    for image in images:
        array = np.asarray(image)
        mask = np.any(array < 246, axis=2)
        ys, xs = np.where(mask)
        if len(xs) == 0:
            raise ValueError("Blank structure image detected")
        boxes.append((int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1))

    width, height = images[0].size
    # REP01 contains an intentionally displaced diagnostic pose extending to the
    # lower image edge. Use the 80th-percentile lower bound so one outlier does
    # not shrink every matched pocket view; the exact same pixel crop is still
    # applied to all six source images.
    crop_box = (
        max(0, min(box[0] for box in boxes) - pad),
        max(0, min(box[1] for box in boxes) - pad),
        min(width, max(box[2] for box in boxes) + pad),
        min(height, int(np.quantile([box[3] for box in boxes], 0.80)) + pad),
    )
    cropped = {path.stem[:5]: image.crop(crop_box) for path, image in zip(paths, images)}
    return cropped, crop_box


def residue_label(row: pd.Series) -> str:
    return f"{str(row['reference_resname']).title()} {row['reference_chain']}{int(row['reference_resid'])}"


def write_panel_source_data(tables: dict[str, pd.DataFrame]) -> None:
    family = tables["family"]
    integrated = tables["integrated"]
    homology = tables["homology"]
    differences = tables["differences"]
    metrics = tables["metrics"]

    family_a = family[
        ["receptor_id", "display_label", "pose_family", "conformer_count", "strict_consensus_count"]
    ].copy()
    family_a.to_csv(DATA / "Figure7a_strict_retention_source_data_v02.tsv", sep="\t", index=False)

    b = integrated[
        [
            "receptor_id",
            "display_label",
            "strict_consensus_count_of_8",
            "consensus_bottleneck_median_A",
            "conditions_open_at_probe1_0A_consensus",
            "refinement_status",
        ]
    ].copy()
    b["plot_x_A"] = b["consensus_bottleneck_median_A"]
    b["left_censored"] = b["receptor_id"].eq("REP01")
    b.loc[b["left_censored"], "plot_x_A"] = 0.35
    b["plotting_note"] = "observed value"
    b.loc[b["left_censored"], "plotting_note"] = "display coordinate only; left-censored <0.40 A"
    b.to_csv(DATA / "Figure7b_access_accommodation_source_data_v02.tsv", sep="\t", index=False)

    metrics.to_csv(DATA / "Figure7c_structure_metrics_source_data_v02.tsv", sep="\t", index=False)

    d = homology[
        [
            "site_residue_group",
            "reference_chain",
            "reference_resid",
            "reference_resname",
            "receptor_id",
            "matched_label",
            "sidechain_centroid_displacement_vs_REP04_A",
            "selection_status",
        ]
    ].copy()
    d.to_csv(DATA / "Figure7d_sidechain_displacement_source_data_v02.tsv", sep="\t", index=False)

    differences.to_csv(DATA / "Figure7e_gate_anchor_source_data_v02.tsv", sep="\t", index=False)


def draw_panel_a(ax: plt.Axes, family: pd.DataFrame, integrated: pd.DataFrame) -> None:
    matrix = (
        family.pivot(index="receptor_id", columns="pose_family", values="strict_consensus_count")
        .reindex(index=RECEPTOR_ORDER, columns=POSE_ORDER)
        .astype(int)
    )
    totals = (
        integrated.set_index("receptor_id")
        .reindex(RECEPTOR_ORDER)["strict_consensus_count_of_8"]
        .astype(int)
    )

    cmap = ListedColormap(["#F1F3F3", "#D9EBE5", "#AFD7CA", "#5CB89D", "#087F60"])
    norm = BoundaryNorm(np.arange(-0.5, 5.5, 1), cmap.N)
    ax.imshow(matrix.to_numpy(), cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")

    for i in range(6):
        for j in range(2):
            value = int(matrix.iloc[i, j])
            ax.text(
                j,
                i,
                f"{value}/4",
                ha="center",
                va="center",
                color="white" if value >= 3 else DARK,
                fontsize=7.4,
                fontweight="bold",
            )
        ax.text(
            1.82,
            i,
            f"{int(totals.iloc[i])}/8",
            ha="center",
            va="center",
            color=RECEPTOR_COLORS[RECEPTOR_ORDER[i]],
            fontsize=7.5,
            fontweight="bold",
        )

    ax.axvline(1.52, color="#A7B1B5", linewidth=0.7)
    ax.text(1.82, -0.73, "Total\n(of 8)", ha="center", va="center", fontsize=6.6, color=MID)
    ax.set_xlim(-0.5, 2.15)
    ax.set_ylim(5.5, -0.5)
    ax.set_xticks([])
    ax.text(0, -0.73, r"OH$\rightarrow$Ni", ha="center", va="center", fontsize=6.8, color=DARK)
    ax.text(1, -0.73, r"NO$_3$$\rightarrow$Ni", ha="center", va="center", fontsize=6.8, color=DARK)
    ax.set_yticks(
        range(6),
        [f"{rid}  {HEATMAP_LABELS[rid]}" for rid in RECEPTOR_ORDER],
    )
    ax.tick_params(axis="y", length=0, labelsize=6.5)
    ax.spines[:].set_visible(False)
    for y in np.arange(0.5, 5.6, 1.0):
        ax.axhline(y, color="white", linewidth=1.0)
    ax.axvline(0.5, color="white", linewidth=1.0)
    panel_heading(
        ax,
        "a",
        "Strict retention varies by receptor",
        letter_x=-0.32,
    )


def draw_panel_b(ax: plt.Axes, integrated: pd.DataFrame) -> None:
    ordered = integrated.set_index("receptor_id").reindex(RECEPTOR_ORDER).reset_index()
    offsets = {
        "REP01": (8, 8),
        "REP02": (8, 7),
        "REP03": (8, -14),
        "REP04": (-35, 7),
        "REP05": (-34, -14),
        "REP06": (8, 8),
    }
    for _, row in ordered.iterrows():
        rid = row["receptor_id"]
        left_censored = rid == "REP01"
        x = 0.35 if left_censored else float(row["consensus_bottleneck_median_A"])
        y = int(row["strict_consensus_count_of_8"])
        open_at_1A = int(row["conditions_open_at_probe1_0A_consensus"]) > 0
        marker = "o" if open_at_1A else "s"
        ax.scatter(
            x,
            y,
            s=62,
            marker=marker,
            facecolor=RECEPTOR_COLORS[rid],
            edgecolor="white",
            linewidth=0.9,
            zorder=4,
        )
        ax.annotate(
            rid,
            (x, y),
            xytext=offsets[rid],
            textcoords="offset points",
            fontsize=7.1,
            color=RECEPTOR_COLORS[rid],
            fontweight="bold",
            ha="left",
        )

    ax.annotate(
        "left-censored <0.40 A",
        xy=(0.35, 0),
        xytext=(0.31, -0.66),
        textcoords="data",
        ha="left",
        va="center",
        fontsize=6.2,
        color=RED,
        arrowprops={"arrowstyle": "-|>", "color": RED, "lw": 0.8},
    )
    ax.axvline(1.0, color="#88969C", linestyle=(0, (4, 3)), linewidth=0.85, zorder=0)
    ax.text(
        1.01,
        0.12,
        "1.0 A probe",
        rotation=90,
        color=MID,
        fontsize=6.2,
        va="bottom",
        ha="left",
    )
    ax.set_xlim(0.27, 1.49)
    ax.set_ylim(-0.82, 5.65)
    ax.set_xticks(np.arange(0.4, 1.5, 0.2))
    ax.set_yticks(range(0, 6))
    ax.set_xlabel("Consensus maximum connected probe radius (A)")
    ax.set_ylabel("Strict retention (of 8)")
    clean_axis(ax)
    legend = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=SLATE,
            markeredgecolor="white",
            markersize=6.3,
            label="Open at 1.0 A",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="none",
            markerfacecolor=SLATE,
            markeredgecolor="white",
            markersize=6.0,
            label="Closed at 1.0 A",
        ),
    ]
    ax.legend(
        handles=legend,
        loc="lower left",
        bbox_to_anchor=(0.0, 0.74),
        frameon=False,
        handletextpad=0.25,
        borderaxespad=0.0,
    )
    panel_heading(
        ax,
        "b",
        "Access and accommodation decouple",
        letter_x=-0.18,
    )


def draw_panel_c(
    fig: plt.Figure,
    parent_spec,
    metrics: pd.DataFrame,
    cropped_images: dict[str, Image.Image],
) -> list[plt.Axes]:
    grid = parent_spec.subgridspec(
        3,
        3,
        height_ratios=[0.10, 1.0, 1.0],
        hspace=0.08,
        wspace=0.08,
    )
    title_ax = fig.add_subplot(grid[0, :])
    panel_axes = [title_ax]
    title_ax.axis("off")
    title_ax.text(
        -0.022,
        0.62,
        "c",
        transform=title_ax.transAxes,
        fontsize=12.2,
        fontweight="bold",
        ha="left",
        va="center",
        clip_on=False,
    )
    title_ax.text(
        0.022,
        0.72,
        "Matched pocket views reveal receptor-specific 3-NOP accommodation",
        transform=title_ax.transAxes,
        fontsize=9.2,
        fontweight="bold",
        ha="left",
        va="center",
    )
    title_ax.text(
        0.022,
        0.16,
        "Identical camera, scale and pixel crop across all six structures",
        transform=title_ax.transAxes,
        fontsize=6.3,
        color=MID,
        ha="left",
        va="center",
    )

    metric_index = metrics.set_index("receptor_id")
    for i, rid in enumerate(RECEPTOR_ORDER):
        cell = grid[1 + i // 3, i % 3].subgridspec(
            3,
            1,
            height_ratios=[0.15, 0.71, 0.14],
            hspace=0.0,
        )
        header = fig.add_subplot(cell[0, 0])
        image_ax = fig.add_subplot(cell[1, 0])
        metric_ax = fig.add_subplot(cell[2, 0])
        panel_axes.extend([header, image_ax, metric_ax])
        for axis in (header, image_ax, metric_ax):
            axis.set_facecolor("white")
            axis.set_xticks([])
            axis.set_yticks([])
            axis.spines[:].set_visible(False)

        status_text, status_color = STATUS[rid]
        row = metric_index.loc[rid]
        orientation = (
            r"OH$\rightarrow$Ni"
            if row["pose_family"] == "hydroxyl_toward_Ni"
            else r"NO$_3$$\rightarrow$Ni"
        )
        header.axhline(0.97, color=status_color, linewidth=3.1, clip_on=False)
        header.text(0.0, 0.58, rid, fontsize=8.2, fontweight="bold", color=DARK, ha="left", va="center")
        header.text(
            1.0,
            0.58,
            SHORT_LABELS[rid],
            fontsize=6.3,
            color=MID,
            ha="right",
            va="center",
        )
        header.text(
            0.0,
            0.06,
            status_text,
            fontsize=5.7,
            color=status_color,
            fontweight="bold",
            ha="left",
            va="bottom",
        )
        header.text(1.0, 0.06, orientation, fontsize=5.8, color=MID, ha="right", va="bottom")

        image_ax.imshow(cropped_images[rid], interpolation="lanczos")
        image_ax.set_aspect("equal")

        color = RED if rid == "REP01" else DARK
        metric_ax.text(
            0.5,
            0.72,
            (
                f"strict {int(row['strict_consensus_count_of_8'])}/8  |  "
                f"O-Ni {row['functional_O_to_Ni_A']:.2f} A  |  "
                f"F430 min {row['ligand_F430_nonNi_min_A']:.2f} A"
            ),
            transform=metric_ax.transAxes,
            ha="center",
            va="center",
            fontsize=5.75,
            color=color,
            fontweight="bold" if rid == "REP01" else "normal",
        )
        metric_ax.text(
            0.5,
            0.20,
            (
                f"gate {row['gate_pose_distance_A']:.2f}   "
                f"anchor {row['anchor_pose_distance_A']:.2f}   "
                f"wall {row['wall_pose_distance_A']:.2f} A"
            ),
            transform=metric_ax.transAxes,
            ha="center",
            va="center",
            fontsize=5.65,
            color=color,
        )
    return panel_axes


def draw_panel_d(
    fig: plt.Figure,
    ax: plt.Axes,
    homology: pd.DataFrame,
    differences: pd.DataFrame,
) -> plt.Axes:
    order = differences["site_residue_group"].tolist()
    pivot = (
        homology.pivot(
            index="site_residue_group",
            columns="receptor_id",
            values="sidechain_centroid_displacement_vs_REP04_A",
        )
        .reindex(index=order, columns=RECEPTOR_ORDER)
        .astype(float)
    )
    cmap = LinearSegmentedColormap.from_list(
        "sidechain_shift",
        ["#F3F5F5", "#C8E0DA", "#61AA9D", "#365B72", "#3F315E"],
    )
    image = ax.imshow(pivot.to_numpy(), aspect="auto", cmap=cmap, vmin=0, vmax=5, interpolation="nearest")
    lookup = differences.set_index("site_residue_group")
    labels = [residue_label(lookup.loc[group]) for group in order]
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            value = float(pivot.iloc[i, j])
            ax.text(
                j,
                i,
                f"{value:.1f}",
                ha="center",
                va="center",
                fontsize=5.8,
                color="white" if value >= 2.8 else DARK,
                fontweight="bold" if (i == 0 and j in (0, 1, 2)) else "normal",
            )
    ax.set_xticks(range(6), RECEPTOR_ORDER)
    ax.set_yticks(range(8), labels)
    ax.tick_params(length=0, labelsize=6.5)
    ax.spines[:].set_visible(False)
    ax.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 8, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    colorbar = fig.colorbar(image, ax=ax, fraction=0.036, pad=0.025)
    colorbar.set_label("Displacement (A)", fontsize=6.5)
    colorbar.ax.tick_params(labelsize=6.0, length=2)
    panel_heading(
        ax,
        "d",
        "Side-chain displacement across receptors",
        "Matched homologs relative to REP04",
        letter_x=-0.28,
    )
    return colorbar.ax


def draw_panel_e(ax: plt.Axes, differences: pd.DataFrame) -> None:
    table = differences.copy()
    table["label"] = table.apply(residue_label, axis=1)
    offsets = {
        "Tyr D340": (-5, 9),
        "Tyr D450": (7, 2),
        "Leu F307": (7, -10),
        "Phe E361": (7, 2),
        "Phe D449": (7, 4),
        "Phe D337": (-42, 10),
        "Ser E365": (7, 3),
        "Tyr E367": (7, 7),
    }
    for _, row in table.iterrows():
        label = row["label"]
        x = float(row["max_sidechain_centroid_displacement_A"])
        y = float(row["selected_pose_distance_range_A"])
        if label == "Tyr D340":
            color, marker, size, weight = PURPLE, "D", 64, "bold"
        elif label == "Tyr E367":
            color, marker, size, weight = GREEN, "o", 58, "bold"
        else:
            color, marker, size, weight = SLATE, "o", 42, "normal"
        ax.scatter(x, y, s=size, marker=marker, color=color, edgecolor="white", linewidth=0.8, zorder=3)
        dx, dy = offsets[label]
        ax.annotate(
            label,
            (x, y),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.15,
            color=color,
            fontweight=weight,
            ha="left",
            va="center",
        )

    ax.set_xlim(0.0, 5.35)
    ax.set_ylim(3.0, 8.75)
    ax.set_xlabel("Maximum side-chain displacement (A)")
    ax.set_ylabel("Selected-pose distance range (A)")
    clean_axis(ax)
    ax.text(
        0.99,
        0.02,
        "Ranges include the REP01 diagnostic pose",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.7,
        color=LIGHT_TEXT,
    )
    panel_heading(
        ax,
        "e",
        "Gate and anchor variability",
        "Maximum structural shift versus selected-pose distance range",
        letter_x=-0.20,
    )


def save_panel_axes(
    fig: plt.Figure,
    filename: str,
    axes: list[plt.Axes],
    pad_inches: float = 0.035,
) -> None:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    display_boxes = [axis.get_tightbbox(renderer) for axis in axes]
    bbox = Bbox.union([box for box in display_boxes if box is not None])
    bbox = bbox.transformed(fig.dpi_scale_trans.inverted())
    width, height = fig.get_size_inches()
    bbox = Bbox.from_extents(
        max(0.0, bbox.x0 - pad_inches),
        max(0.0, bbox.y0 - pad_inches),
        min(width, bbox.x1 + pad_inches),
        min(height, bbox.y1 + pad_inches),
    )
    fig.savefig(PANELS / f"{filename}.pdf", bbox_inches=bbox, pad_inches=0.01, facecolor="white")
    fig.savefig(PANELS / f"{filename}.png", dpi=600, bbox_inches=bbox, pad_inches=0.01, facecolor="white")


def build_figure(tables: dict[str, pd.DataFrame]) -> tuple[Path, tuple[int, int, int, int]]:
    configure_matplotlib()
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    PANELS.mkdir(parents=True, exist_ok=True)

    paths = [STRUCTURES / f"{rid}_F430_3NOP_labelled_v02.png" for rid in RECEPTOR_ORDER]
    cropped_images, crop_box = shared_crop_images(paths)

    fig = plt.figure(figsize=(7.20, 9.35), facecolor="white")
    outer = fig.add_gridspec(
        3,
        2,
        width_ratios=[1.03, 1.0],
        height_ratios=[1.02, 2.12, 1.10],
        left=0.210,
        right=0.975,
        top=0.958,
        bottom=0.108,
        wspace=0.38,
        hspace=0.27,
    )

    ax_a = fig.add_subplot(outer[0, 0])
    ax_b = fig.add_subplot(outer[0, 1])
    draw_panel_a(ax_a, tables["family"], tables["integrated"])
    draw_panel_b(ax_b, tables["integrated"])
    axes_c = draw_panel_c(fig, outer[1, :], tables["metrics"], cropped_images)
    ax_d = fig.add_subplot(outer[2, 0])
    ax_e = fig.add_subplot(outer[2, 1])
    colorbar_ax_d = draw_panel_d(fig, ax_d, tables["homology"], tables["differences"])
    draw_panel_e(ax_e, tables["differences"])

    fig.text(
        0.210,
        0.018,
        "Static CPU refinement of pre-positioned 3-NOP poses; Ni was a geometric reference and excluded from scoring. REP01 is diagnostic only.\n"
        "Values quantify local accommodation, not binding affinity, entry kinetics, Ni-coordination chemistry, MD or biological replication.",
        ha="left",
        va="bottom",
        fontsize=5.75,
        color=MID,
        linespacing=1.25,
    )

    base = OUTPUTS / "Figure7_3NOP_structure_dependent_accommodation_v02"
    fig.savefig(base.with_suffix(".pdf"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".svg"), dpi=600, facecolor="white")
    fig.savefig(base.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(
        base.with_suffix(".tiff"),
        dpi=600,
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )

    panel_axes = {
        "Figure7a_strict_pose_retention_v02": [ax_a],
        "Figure7b_access_accommodation_v02": [ax_b],
        "Figure7c_matched_pocket_views_v02": axes_c,
        "Figure7d_sidechain_displacement_v02": [ax_d, colorbar_ax_d],
        "Figure7e_gate_anchor_variability_v02": [ax_e],
    }
    for filename, axes in panel_axes.items():
        save_panel_axes(fig, filename, axes)

    plt.close(fig)
    return base, crop_box


def write_manifest(base: Path, crop_box: tuple[int, int, int, int]) -> None:
    files = sorted(
        path
        for folder in (DATA, STRUCTURES, OUTPUTS)
        for path in folder.rglob("*")
        if path.is_file()
    )
    rows = [
        {
            "relative_path": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in files
    ]
    pd.DataFrame(rows).to_csv(QA / "Figure7_v02_SHA256SUMS.tsv", sep="\t", index=False)
    metadata = {
        "schema_version": "Figure7-refined-static-accommodation-v02",
        "main_figure_base": str(base.relative_to(ROOT)),
        "shared_structure_crop_box_pixels": list(crop_box),
        "structure_source_dimensions_pixels": [2200, 1700],
        "main_figure_inches": [7.20, 9.35],
        "raster_dpi": 600,
        "formal_strict_retention_totals_REP01_to_REP06": [0, 2, 1, 5, 2, 4],
        "interpretation_boundary": (
            "Local accommodation of pre-positioned poses; not binding affinity, kinetics, "
            "Ni-coordination chemistry, MD or biological replication."
        ),
    }
    (QA / "Figure7_v02_build_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    QA.mkdir(parents=True, exist_ok=True)
    tables = load_inputs()
    qa_rows = validate_inputs(tables)
    pd.DataFrame(qa_rows).to_csv(QA / "Figure7_v02_data_QA.tsv", sep="\t", index=False)
    write_panel_source_data(tables)
    base, crop_box = build_figure(tables)
    write_manifest(base, crop_box)
    print(json.dumps({"status": "PASS", "main_figure": str(base), "shared_crop_box": crop_box}))


if __name__ == "__main__":
    main()
