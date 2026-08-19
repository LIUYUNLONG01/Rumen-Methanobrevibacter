#!/usr/bin/env python3
"""Assemble the editorial Figure 4 and five standalone panels."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageChops
from scipy.stats import mannwhitneyu


VERSION = "v03_editorial"
STEM = f"Figure4_HypA_structural_divergence_{VERSION}"

COLORS = {
    "canonical": "#2F628F",
    "linked": "#DB642E",
    "gold": "#E59A17",
    "purple": "#7950A0",
    "teal": "#178879",
    "bluegray": "#57778E",
    "dark": "#22272B",
    "mid": "#6C747A",
    "gray": "#AAB1B6",
    "darkgray": "#59646B",
    "line": "#C8CDD1",
    "grid": "#E5E8EA",
    "pale": "#F1F3F4",
}

PRIORITY_CLASS = {
    "Q43K": "Charge change",
    "F46Y": "Hydrophobic/aromatic",
    "L48F": "Hydrophobic/aromatic",
    "C52S": "Cys change",
    "I68T": "Other polar",
    "E71K": "Charge change",
    "E101G": "Charge change",
}

CLASS_COLOR = {
    "Charge change": COLORS["purple"],
    "Hydrophobic/aromatic": COLORS["gold"],
    "Cys change": COLORS["teal"],
    "Other polar": COLORS["bluegray"],
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", required=True, type=Path)
    return parser.parse_args()


def setup_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 7.2,
            "axes.titlesize": 8.7,
            "axes.labelsize": 7.3,
            "xtick.labelsize": 6.1,
            "ytick.labelsize": 6.1,
            "legend.fontsize": 5.9,
            "axes.linewidth": 0.60,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "savefig.bbox": "tight",
        }
    )


def panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.065,
        1.025,
        label,
        transform=ax.transAxes,
        fontsize=11.2,
        fontweight="bold",
        ha="left",
        va="top",
        color="#111111",
        clip_on=False,
    )


def title(ax: plt.Axes, label: str, text: str, fontsize: float = 8.7) -> None:
    panel_label(ax, label)
    ax.text(
        0.0,
        1.012,
        text,
        transform=ax.transAxes,
        fontsize=fontsize,
        fontweight="bold",
        ha="left",
        va="top",
        color="#151719",
        clip_on=False,
    )


def trim_white(path: Path, margin: int = 24) -> np.ndarray:
    image = Image.open(path).convert("RGB")
    background = Image.new("RGB", image.size, (255, 255, 255))
    diff = ImageChops.difference(image, background).convert("L")
    bbox = diff.point(lambda value: 255 if value > 9 else 0).getbbox()
    if bbox:
        left, top, right, bottom = bbox
        image = image.crop(
            (
                max(0, left - margin),
                max(0, top - margin),
                min(image.width, right + margin),
                min(image.height, bottom + margin),
            )
        )
    return np.asarray(image)


def clean_axis(ax: plt.Axes, grid_axis: str = "y") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines["left"].set_color("#7A8388")
    ax.spines["bottom"].set_color("#7A8388")
    ax.tick_params(colors="#4D565B", width=0.65, length=3)
    ax.grid(axis=grid_axis, color=COLORS["grid"], linewidth=0.60, zorder=0)


def load_data(root: Path) -> dict[str, pd.DataFrame]:
    source = root / "source_data"
    data = {
        "reference": pd.read_csv(source / "Figure4ab_reference_pair_source_data_v01.tsv", sep="\t"),
        "rmsd": pd.read_csv(source / "Figure4c_pairwise_core_RMSD_source_data_v01.tsv", sep="\t"),
        "rmsd_summary": pd.read_csv(source / "Figure4c_RMSD_summary_v01.tsv", sep="\t"),
        "paired": pd.read_csv(source / "Figure4d_paired_Cys_features_v01.tsv", sep="\t"),
        "shifts": pd.read_csv(source / "Figure4e_fixed_shifts_source_data_v01.tsv", sep="\t"),
        "findings": pd.read_csv(source / "Figure4_key_findings_v01.tsv", sep="\t"),
        "registry": pd.read_csv(source / "Figure4_structure_query_registry_v01.tsv", sep="\t"),
    }
    data["rmsd"]["includes_HAP0036"] = (
        data["rmsd"]["structure_1"].str.contains("HAP0036")
        | data["rmsd"]["structure_2"].str.contains("HAP0036")
    )
    data["shifts"]["display_class"] = data["shifts"]["shift_label"].map(PRIORITY_CLASS)
    return data


def rank_sum_tests(data: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rmsd = data["rmsd"]
    pairs = [
        ("WITHIN_CANONICAL", "WITHIN_LINKED"),
        ("WITHIN_CANONICAL", "BETWEEN_PARALOGS"),
        ("WITHIN_LINKED", "BETWEEN_PARALOGS"),
    ]
    rows = []
    for first, second in pairs:
        a = rmsd.loc[rmsd["comparison_class"].eq(first), "core_CA_RMSD_A"].dropna()
        b = rmsd.loc[rmsd["comparison_class"].eq(second), "core_CA_RMSD_A"].dropna()
        test = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic")
        rows.append(
            {
                "group_1": first,
                "group_2": second,
                "n_1": len(a),
                "n_2": len(b),
                "U": float(test.statistic),
                "two_sided_asymptotic_P": float(test.pvalue),
                "interpretation_guardrail": "descriptive_pairwise_distances_not_independent",
            }
        )
    return pd.DataFrame(rows)


def draw_a(ax: plt.Axes, data: dict[str, pd.DataFrame], root: Path) -> None:
    title(ax, "a", "Canonical and MCRII-linked HypA retain the same fold")
    ax.set_axis_off()
    reference = data["reference"].iloc[0]
    ax.text(
        0.002,
        0.875,
        f"{100 * float(reference['pair_sequence_identity']):.1f}% sequence identity\n"
        f"Core RMSD {float(reference['pair_core_CA_RMSD_A']):.2f} $\\AA$ | "
        f"{100 * float(reference['pair_core_fraction']):.1f}% aligned",
        transform=ax.transAxes,
        fontsize=6.35,
        color=COLORS["dark"],
        va="top",
        linespacing=1.25,
    )
    image = trim_white(
        root / "outputs/structure_renders_v03_editorial/Figure4a_full_fold_overlay_v03_editorial.png",
        margin=18,
    )
    image_ax = ax.inset_axes([0.055, 0.125, 0.925, 0.760])
    image_ax.imshow(image, interpolation="lanczos")
    image_ax.set_axis_off()
    image_ax.set_zorder(0)
    ax.patch.set_alpha(0)
    ax.set_zorder(2)
    ax.add_patch(
        Ellipse(
            (0.875, 0.440),
            0.205,
            0.360,
            transform=ax.transAxes,
            fill=False,
            edgecolor="#AAB0B5",
            linewidth=0.75,
            linestyle=(0, (3, 3)),
        )
    )
    handles = [
        Line2D([0], [0], color=COLORS["canonical"], lw=5, label="Canonical HAP0041"),
        Line2D([0], [0], color=COLORS["linked"], lw=5, label="Linked HAP0007"),
        Line2D([0], [0], color=COLORS["gold"], lw=5, label="Four-Cys scaffold"),
    ]
    ax.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.000, -0.005),
        frameon=False,
        borderaxespad=0,
        handlelength=1.45,
        labelspacing=0.30,
    )


def label_box(ax: plt.Axes, x: float, y: float, text: str, color: str) -> None:
    ax.text(
        x,
        y,
        text,
        transform=ax.transAxes,
        fontsize=5.35,
        color=color,
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#AEB8C3", lw=0.55, alpha=0.96),
    )


def draw_b(ax: plt.Axes, data: dict[str, pd.DataFrame], root: Path) -> None:
    title(ax, "b", "Four-Cys scaffold geometry is conserved")
    ax.set_axis_off()
    ax.text(0.005, 0.875, "Canonical:", transform=ax.transAxes, fontsize=6.2, color=COLORS["dark"])
    ax.text(0.182, 0.875, "C73/C76/C96/C99", transform=ax.transAxes, fontsize=6.2, fontweight="bold", color=COLORS["canonical"])
    ax.text(0.005, 0.815, "Linked:", transform=ax.transAxes, fontsize=6.2, color=COLORS["dark"])
    ax.text(0.182, 0.815, "C73/C76/C95/C98", transform=ax.transAxes, fontsize=6.2, fontweight="bold", color=COLORS["linked"])

    paths = [
        root / "outputs/structure_renders_v03_editorial/Figure4b_four_Cys_view1_v03_editorial.png",
        root / "outputs/structure_renders_v03_editorial/Figure4b_four_Cys_view2_v03_editorial.png",
    ]
    positions = [[0.010, 0.175, 0.470, 0.625], [0.520, 0.175, 0.470, 0.625]]
    for path, position in zip(paths, positions):
        image_ax = ax.inset_axes(position)
        image_ax.imshow(trim_white(path, margin=18), interpolation="lanczos")
        image_ax.set_axis_off()
        image_ax.set_zorder(0)

    arrow = FancyArrowPatch(
        (0.475, 0.505),
        (0.525, 0.505),
        transform=ax.transAxes,
        arrowstyle="-|>",
        connectionstyle="arc3,rad=-0.75",
        mutation_scale=8,
        linewidth=0.65,
        color=COLORS["dark"],
    )
    ax.add_patch(arrow)
    ax.text(0.500, 0.565, r"$90^{\circ}$", transform=ax.transAxes, fontsize=5.6, ha="center", va="center")
    label_box(ax, 0.130, 0.610, "C73", COLORS["canonical"])
    label_box(ax, 0.385, 0.555, "C76", COLORS["canonical"])
    label_box(ax, 0.390, 0.295, "C96/95", COLORS["linked"])
    label_box(ax, 0.875, 0.335, "C99/98", COLORS["linked"])

    median_delta = float(data["paired"]["delta_quartet_max_distance_A"].median())
    ax.text(
        0.50,
        0.055,
        f"Paired median $\\Delta$max distance = {median_delta:+.2f} $\\AA$",
        transform=ax.transAxes,
        fontsize=6.15,
        ha="center",
        va="center",
        color=COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.30", fc="#F7F6F8", ec="#C8C4CF", lw=0.55),
    )


def bracket(ax: plt.Axes, x1: float, x2: float, y: float, text: str) -> None:
    height = 0.035
    ax.plot([x1, x1, x2, x2], [y, y + height, y + height, y], color="#687178", lw=0.60, clip_on=False)
    ax.text((x1 + x2) / 2, y + height + 0.018, text, ha="center", va="bottom", fontsize=5.45, color=COLORS["dark"])


def draw_c(ax: plt.Axes, data: dict[str, pd.DataFrame], _root: Path) -> None:
    title(ax, "c", "HypA paralogs diverge beyond within-class variation", fontsize=7.55)
    rmsd = data["rmsd"]
    order = ["WITHIN_CANONICAL", "WITHIN_LINKED", "BETWEEN_PARALOGS"]
    labels = ["Within\ncanonical", "Within\nlinked", "Between\nparalogs"]
    colors = [COLORS["canonical"], COLORS["linked"], COLORS["darkgray"]]
    values = [rmsd.loc[rmsd["comparison_class"].eq(group), "core_CA_RMSD_A"].dropna().to_numpy() for group in order]
    box = ax.boxplot(
        values,
        positions=np.arange(3),
        widths=0.52,
        showfliers=False,
        patch_artist=True,
        medianprops={"color": "white", "lw": 1.35},
        whiskerprops={"color": "#697278", "lw": 0.65},
        capprops={"color": "#697278", "lw": 0.65},
    )
    for patch, color in zip(box["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_edgecolor(color)
        patch.set_alpha(0.94)

    rng = np.random.default_rng(20260816)
    for index, (group, color) in enumerate(zip(order, colors)):
        subset = rmsd.loc[rmsd["comparison_class"].eq(group)].reset_index(drop=True)
        jitter = rng.normal(index, 0.060, len(subset))
        special = subset["includes_HAP0036"].to_numpy(dtype=bool)
        ax.scatter(jitter[~special], subset.loc[~special, "core_CA_RMSD_A"], s=10, facecolor="white", edgecolor=color, linewidth=0.55, alpha=0.72, zorder=3)
        ax.scatter(jitter[special], subset.loc[special, "core_CA_RMSD_A"], s=13, facecolor="white", edgecolor=color, linewidth=0.75, alpha=0.92, zorder=4)
        median = float(np.median(values[index]))
        ax.text(index, median + 0.105, f"{median:.2f}", ha="center", va="bottom", fontsize=6.25, fontweight="bold", color=color)
        ax.text(index, 0.055, f"n={len(values[index])}", ha="center", va="bottom", fontsize=5.45, fontstyle="italic", color=COLORS["dark"])

    tests = rank_sum_tests(data).set_index(["group_1", "group_2"])
    p01 = float(tests.loc[(order[0], order[1]), "two_sided_asymptotic_P"])
    p02 = float(tests.loc[(order[0], order[2]), "two_sided_asymptotic_P"])
    p12 = float(tests.loc[(order[1], order[2]), "two_sided_asymptotic_P"])
    bracket(ax, 0, 1, 1.48, f"P={p01:.3f}")
    bracket(ax, 1, 2, 1.64, "P<0.001" if p12 < 0.001 else f"P={p12:.3f}")
    bracket(ax, 0, 2, 1.82, "P<0.001" if p02 < 0.001 else f"P={p02:.3f}")
    ax.set_xticks(np.arange(3), labels)
    for tick, color in zip(ax.get_xticklabels(), colors):
        tick.set_color(color)
        tick.set_fontweight("bold")
    ax.set_ylabel(r"Core C$\alpha$ RMSD ($\AA$)")
    ax.set_ylim(0, 2.18)
    ax.set_xlim(-0.55, 2.55)
    clean_axis(ax, "y")
    ax.text(0.99, -0.235, "Open: low-confidence HAP0036; descriptive rank-sum P values; pairwise distances are not independent.", transform=ax.transAxes, fontsize=4.40, color=COLORS["mid"], ha="right", va="top")


def short_pair_label(row: pd.Series) -> str:
    canonical = str(row["canonical_id"]).split("HAP")[-1]
    linked = str(row["linked_id"]).split("HAP")[-1]
    return f"H{canonical} / H{linked}"


def draw_d(ax: plt.Axes, data: dict[str, pd.DataFrame], _root: Path) -> None:
    title(ax, "d", "Linked HypA elevates Cys SASA")
    paired = data["paired"].sort_values("delta_Cys_SASA_A2").reset_index(drop=True)
    values = paired["delta_Cys_SASA_A2"].to_numpy()
    y = np.arange(len(paired))
    ax.axvline(0, color="#8C959A", lw=0.75, zorder=0)
    ax.hlines(y, np.minimum(0, values), np.maximum(0, values), color="#C6CCD0", lw=0.90, zorder=1)
    for index, row in paired.iterrows():
        special = bool(row["includes_HAP0036"])
        ax.scatter(
            float(row["delta_Cys_SASA_A2"]),
            index,
            s=34,
            facecolor="white" if special else COLORS["teal"],
            edgecolor=COLORS["teal"],
            linewidth=0.95,
            zorder=3,
        )
    median = float(paired["delta_Cys_SASA_A2"].median())
    ax.axvline(median, color=COLORS["teal"], lw=1.15, linestyle="--", zorder=0)
    ax.set_yticks(y, [short_pair_label(row) for _, row in paired.iterrows()])
    ax.set_xlabel(r"Linked - canonical Cys SASA ($\AA^2$)")
    ax.set_xlim(-0.55, 11.1)
    clean_axis(ax, "x")
    ax.grid(axis="y", visible=False)
    ax.scatter([], [], s=32, facecolor="white", edgecolor=COLORS["teal"], linewidth=0.9, label="HAP0036 pair")
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.905), frameon=False, handletextpad=0.25, borderaxespad=0.15)
    ax.text(
        0.98,
        0.055,
        f"Median {median:+.2f} $\\AA^2$\nExploratory paired P = 0.0156",
        transform=ax.transAxes,
        fontsize=5.75,
        ha="right",
        va="bottom",
        color=COLORS["teal"],
        linespacing=1.25,
    )


def draw_structure_legend(ax: plt.Axes) -> None:
    items = [
        (COLORS["purple"], "Charge change"),
        (COLORS["gold"], "Hydrophobic/aromatic"),
        (COLORS["teal"], "Cys change"),
        (COLORS["bluegray"], "Other polar"),
    ]
    for index, (color, text) in enumerate(items):
        y = 0.520 - index * 0.118
        ax.scatter([0.020], [y], transform=ax.transAxes, s=28, facecolor=color, edgecolor="white", linewidth=0.4)
        ax.text(0.057, y, text, transform=ax.transAxes, fontsize=5.15, va="center", color=COLORS["dark"])


def draw_priority_chart(ax: plt.Axes, data: dict[str, pd.DataFrame]) -> None:
    shifts = data["shifts"].sort_values("alignment_position_1based")
    ax.axhline(0, color="#929A9E", lw=0.90)
    nonpriority = shifts.loc[~shifts["priority"].astype(bool)]
    ax.scatter(nonpriority["alignment_position_1based"], np.zeros(len(nonpriority)), s=22, facecolor=COLORS["gray"], edgecolor="white", linewidth=0.45, zorder=3)
    offsets = {
        "Q43K": 0.88,
        "F46Y": 0.56,
        "L48F": -0.62,
        "C52S": -0.90,
        "I68T": 0.90,
        "E71K": 0.56,
        "E101G": -0.66,
    }
    priority = shifts.loc[shifts["priority"].astype(bool)]
    for _, row in priority.iterrows():
        label = str(row["shift_label"])
        color = CLASS_COLOR[PRIORITY_CLASS[label]]
        x = float(row["alignment_position_1based"])
        offset = offsets[label]
        ax.vlines(x, 0, offset * 0.70, color=color, lw=0.80)
        ax.scatter([x], [0], s=44, facecolor=color, edgecolor="white", linewidth=0.65, zorder=4)
        ax.text(x, offset * 0.70 + (0.035 if offset > 0 else -0.035), label, fontsize=5.55, fontweight="bold", color=color, ha="center", va="bottom" if offset > 0 else "top")
    ax.set_xlim(0, 124)
    ax.set_ylim(-0.93, 0.93)
    ax.set_xticks([1, 20, 40, 60, 80, 100, 120])
    ax.set_yticks([])
    ax.set_xlabel("HypA alignment position")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#7A8388")
    ax.tick_params(axis="x", colors="#4D565B", width=0.65, length=3)


def summary_box(ax: plt.Axes) -> None:
    ax.set_axis_off()
    ax.add_patch(
        FancyBboxPatch(
            (0.04, 0.10),
            0.92,
            0.80,
            boxstyle="round,pad=0.018,rounding_size=0.035",
            facecolor="white",
            edgecolor="#BBC1C5",
            linewidth=0.65,
            linestyle=(0, (3, 2)),
        )
    )
    ax.text(0.12, 0.83, "Seven priority\nfixed shifts", fontsize=5.55, va="top", color=COLORS["dark"], fontweight="bold")
    rows = [
        ("3", "Charge changes", COLORS["purple"]),
        ("2", "Hydrophobic /\naromatic", COLORS["gold"]),
        ("1", "Cys change", COLORS["teal"]),
        ("1", "Other polar", COLORS["bluegray"]),
    ]
    for index, (count, label, color) in enumerate(rows):
        y = 0.570 - index * 0.145
        ax.text(0.12, y, count, fontsize=6.3, fontweight="bold", color=color, va="center")
        ax.text(0.31, y, label, fontsize=4.85, color=color, va="center")


def draw_e(ax: plt.Axes, data: dict[str, pd.DataFrame], root: Path) -> None:
    title(ax, "e", "Fixed shifts map across the HypA fold")
    ax.set_axis_off()
    ax.text(0.525, 1.012, "Priority fixed shifts", transform=ax.transAxes, fontsize=8.25, fontweight="bold", ha="left", va="top", color="#151719")

    paths = [
        root / "outputs/structure_renders_v03_editorial/Figure4e_priority_shifts_view1_v03_editorial.png",
        root / "outputs/structure_renders_v03_editorial/Figure4e_priority_shifts_view2_v03_editorial.png",
    ]
    image_positions = [[0.140, 0.175, 0.185, 0.675], [0.325, 0.175, 0.185, 0.675]]
    for path, position in zip(paths, image_positions):
        image_ax = ax.inset_axes(position)
        image_ax.imshow(trim_white(path, margin=20), interpolation="lanczos")
        image_ax.set_axis_off()
        image_ax.set_zorder(0)
    arrow = FancyArrowPatch(
        (0.292, 0.570),
        (0.330, 0.570),
        transform=ax.transAxes,
        arrowstyle="-|>",
        connectionstyle="arc3,rad=-0.75",
        mutation_scale=8,
        linewidth=0.65,
        color=COLORS["dark"],
    )
    ax.add_patch(arrow)
    ax.text(0.311, 0.625, r"$90^{\circ}$", transform=ax.transAxes, fontsize=5.4, ha="center")
    draw_structure_legend(ax)

    chart = ax.inset_axes([0.525, 0.235, 0.350, 0.620])
    draw_priority_chart(chart, data)
    summary = ax.inset_axes([0.885, 0.190, 0.112, 0.690])
    summary_box(summary)

    ax.patch.set_alpha(0)
    ax.set_zorder(3)

    ax.text(
        0.50,
        0.050,
        "Predicted apo structures; no metal identity, occupancy or direct MCRII interaction inferred.",
        transform=ax.transAxes,
        fontsize=5.20,
        color=COLORS["mid"],
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F5F3F7", ec="none"),
    )


def assert_frozen_metrics(data: dict[str, pd.DataFrame], root: Path) -> list[tuple[str, str, str]]:
    checks: list[tuple[str, str, str]] = []

    def check(name: str, condition: bool, detail: str) -> None:
        if not condition:
            raise AssertionError(f"{name}: {detail}")
        checks.append((name, "PASS", detail))

    reference = data["reference"]
    check("reference_rows", len(reference) == 2, f"observed={len(reference)}; expected=2")
    check("sequence_identity", np.isclose(float(reference.iloc[0]["pair_sequence_identity"]), 0.4789915966386555), f"observed={float(reference.iloc[0]['pair_sequence_identity']):.12f}")
    check("reference_core_RMSD", np.isclose(float(reference.iloc[0]["pair_core_CA_RMSD_A"]), 1.590218424797058), f"observed={float(reference.iloc[0]['pair_core_CA_RMSD_A']):.12f}")
    check("reference_core_fraction", np.isclose(float(reference.iloc[0]["pair_core_fraction"]), 0.9243697478991596), f"observed={float(reference.iloc[0]['pair_core_fraction']):.12f}")
    rmsd = data["rmsd"]
    counts = rmsd["comparison_class"].value_counts().to_dict()
    check("RMSD_group_counts", counts == {"BETWEEN_PARALOGS": 56, "WITHIN_CANONICAL": 28, "WITHIN_LINKED": 21}, f"observed={counts}")
    expected_medians = {"WITHIN_CANONICAL": 0.772825688123703, "WITHIN_LINKED": 0.9165766835212708, "BETWEEN_PARALOGS": 1.4112541675567627}
    observed_medians = rmsd.groupby("comparison_class")["core_CA_RMSD_A"].median().to_dict()
    check("RMSD_medians", all(np.isclose(observed_medians[key], value) for key, value in expected_medians.items()), f"observed={observed_medians}")
    tests = rank_sum_tests(data)
    p01 = float(tests.iloc[0]["two_sided_asymptotic_P"])
    check("within_class_rank_sum_P", np.isclose(p01, 0.014101370363452673), f"observed={p01:.12g}; displayed_as_P=0.014")
    check("between_paralog_rank_sum_P", bool((tests.iloc[1:]["two_sided_asymptotic_P"] < 0.001).all()), f"observed={tests.iloc[1:]['two_sided_asymptotic_P'].tolist()}")
    paired = data["paired"]
    check("paired_count", len(paired) == 8, f"observed={len(paired)}; expected=8")
    check("median_Cys_SASA_delta", np.isclose(float(paired["delta_Cys_SASA_A2"].median()), 7.24630588026473), f"observed={float(paired['delta_Cys_SASA_A2'].median()):.12f}")
    check("median_quartet_delta", np.isclose(float(paired["delta_quartet_max_distance_A"].median()), -0.07150077819824219), f"observed={float(paired['delta_quartet_max_distance_A'].median()):.12f}")
    shifts = data["shifts"]
    check("fixed_shift_count", len(shifts) == 16, f"observed={len(shifts)}; expected=16")
    check("priority_shift_count", int(shifts["priority"].astype(bool).sum()) == 7, f"observed={int(shifts['priority'].astype(bool).sum())}; expected=7")
    display_counts = shifts.loc[shifts["priority"].astype(bool), "display_class"].value_counts().to_dict()
    check("priority_display_classes", display_counts == {"Charge change": 3, "Hydrophobic/aromatic": 2, "Cys change": 1, "Other polar": 1}, f"observed={display_counts}")
    check("rank1_PDB_count", len(list((root / "inputs/selected_rank1_models").glob("*.pdb"))) == 15, f"observed={len(list((root / 'inputs/selected_rank1_models').glob('*.pdb')))}; expected=15")
    return checks


def draw_main(data: dict[str, pd.DataFrame], root: Path) -> plt.Figure:
    fig = plt.figure(figsize=(7.50, 7.12), constrained_layout=False)
    grid = fig.add_gridspec(
        3,
        2,
        width_ratios=[0.505, 0.495],
        height_ratios=[0.335, 0.275, 0.390],
        left=0.055,
        right=0.988,
        bottom=0.035,
        top=0.982,
        wspace=0.135,
        hspace=0.275,
    )
    axes = {
        "a": fig.add_subplot(grid[0, 0]),
        "b": fig.add_subplot(grid[0, 1]),
        "c": fig.add_subplot(grid[1, 0]),
        "d": fig.add_subplot(grid[1, 1]),
        "e": fig.add_subplot(grid[2, :]),
    }
    draw_a(axes["a"], data, root)
    draw_b(axes["b"], data, root)
    draw_c(axes["c"], data, root)
    draw_d(axes["d"], data, root)
    draw_e(axes["e"], data, root)
    return fig


def draw_panel(label: str, data: dict[str, pd.DataFrame], root: Path) -> plt.Figure:
    sizes = {"a": (3.85, 2.65), "b": (3.75, 2.65), "c": (3.85, 2.70), "d": (3.75, 2.70), "e": (7.40, 2.95)}
    margins = {
        "a": [0.095, 0.045, 0.985, 0.950],
        "b": [0.100, 0.045, 0.985, 0.950],
        "c": [0.115, 0.165, 0.985, 0.950],
        "d": [0.175, 0.150, 0.985, 0.950],
        "e": [0.055, 0.040, 0.990, 0.950],
    }
    fig = plt.figure(figsize=sizes[label], constrained_layout=False)
    left, bottom, right, top = margins[label]
    ax = fig.add_axes([left, bottom, right - left, top - bottom])
    {"a": draw_a, "b": draw_b, "c": draw_c, "d": draw_d, "e": draw_e}[label](ax, data, root)
    return fig


def save_figure(fig: plt.Figure, base: Path, png_dpi: int = 600) -> None:
    fig.savefig(base.with_suffix(".pdf"), facecolor="white")
    fig.savefig(base.with_suffix(".svg"), facecolor="white")
    fig.savefig(base.with_suffix(".png"), dpi=png_dpi, facecolor="white")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render_outputs(data: dict[str, pd.DataFrame], root: Path) -> None:
    output = root / "outputs"
    panels = output / "panels_v03_editorial"
    qa_dir = root / "QA"
    provenance = root / "provenance"
    source = root / "source_data"
    for directory in [output, panels, qa_dir, provenance]:
        directory.mkdir(parents=True, exist_ok=True)

    tests = rank_sum_tests(data)
    tests.to_csv(source / "Figure4c_descriptive_rank_sum_tests_v03.tsv", sep="\t", index=False)
    display = data["shifts"].loc[data["shifts"]["priority"].astype(bool), ["alignment_position_1based", "reference_HAP0041_residue", "shift_label", "display_class"]].copy()
    display["display_color"] = display["display_class"].map(CLASS_COLOR)
    display.to_csv(source / "Figure4e_priority_shift_display_classes_v03.tsv", sep="\t", index=False)

    checks = assert_frozen_metrics(data, root)
    main = draw_main(data, root)
    main_base = output / STEM
    save_figure(main, main_base)
    main.savefig(output / f"{STEM}_preview.png", dpi=180, facecolor="white")
    plt.close(main)

    for label in "abcde":
        panel = draw_panel(label, data, root)
        save_figure(panel, panels / f"Figure4_panel_{label}_{VERSION}")
        plt.close(panel)

    expected = [main_base.with_suffix(extension) for extension in [".pdf", ".svg", ".png"]]
    expected.append(output / f"{STEM}_preview.png")
    expected.extend(panels / f"Figure4_panel_{label}_{VERSION}{extension}" for label in "abcde" for extension in [".pdf", ".svg", ".png"])
    for path in expected:
        if not path.exists() or path.stat().st_size == 0:
            raise AssertionError(f"missing or empty output: {path}")
    checks.append(("output_files", "PASS", f"observed={len(expected)}; expected=19"))
    with Image.open(main_base.with_suffix(".png")) as image:
        width, height = image.size
    if width < 4000 or height < 4000:
        raise AssertionError(f"main PNG below publication raster target: {width}x{height}")
    checks.append(("main_png_dimensions", "PASS", f"{width}x{height} pixels at 600 dpi"))
    svg = main_base.with_suffix(".svg").read_text(encoding="utf-8")
    required = ["P=0.014", "pairwise distances are not independent", "no metal identity"]
    missing = [token for token in required if token not in svg]
    if missing:
        raise AssertionError(f"required statistical or interpretation guardrail missing: {missing}")
    checks.append(("statistical_guardrail", "PASS", "P=0.014 displayed; pairwise-distance non-independence stated"))
    checks.append(("structural_guardrail", "PASS", "apo prediction and no-metal/direct-interaction boundary stated"))

    pd.DataFrame(checks, columns=["check", "status", "detail"]).to_csv(
        qa_dir / f"Figure4_{VERSION}_data_and_render_QA.tsv",
        sep="\t",
        index=False,
    )
    manifest = [
        {"artifact": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in expected
    ]
    pd.DataFrame(manifest).to_csv(
        provenance / f"Figure4_{VERSION}_artifact_manifest.tsv",
        sep="\t",
        index=False,
    )
    print(output / f"{STEM}_preview.png")


def main() -> None:
    args = parse_args()
    root = args.project_dir.resolve()
    setup_style()
    data = load_data(root)
    render_outputs(data, root)


if __name__ == "__main__":
    main()
