#!/usr/bin/env python3
"""Assemble the editorial Figure 5 and its standalone panels from frozen data."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageChops


VERSION = "v02_editorial"
STEM = f"Figure5_McrA_PTM_C452A_validation_{VERSION}"

COLORS = {
    "MCRI": "#2F628F",
    "MCRII": "#D96C32",
    "C452A": "#7950A0",
    "teal": "#2F8F8A",
    "dark": "#22272B",
    "mid": "#6D747A",
    "line": "#C9CED3",
    "pale": "#ECEFF1",
    "parent": "#F1F2F3",
    "other": "#555B61",
    "near5": "#C8443B",
    "near10": "#E39A24",
    "mapped": "#AAB0B5",
    "green": "#2D8A78",
    "below": "#D8DCE0",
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
            "axes.titlesize": 8.6,
            "axes.labelsize": 7.2,
            "xtick.labelsize": 5.7,
            "ytick.labelsize": 5.7,
            "legend.fontsize": 5.9,
            "axes.linewidth": 0.55,
            "lines.linewidth": 0.8,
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
        -0.070,
        1.025,
        label,
        transform=ax.transAxes,
        fontsize=11.2,
        fontweight="bold",
        va="top",
        ha="left",
        color="#111111",
        clip_on=False,
    )


def title(ax: plt.Axes, label: str, text: str) -> None:
    panel_label(ax, label)
    ax.text(
        0.0,
        1.015,
        text,
        transform=ax.transAxes,
        fontsize=8.6,
        fontweight="bold",
        va="top",
        ha="left",
        color="#151719",
        clip_on=False,
    )


def trim_white(path: Path, margin: int = 20) -> np.ndarray:
    image = Image.open(path).convert("RGB")
    background = Image.new("RGB", image.size, (255, 255, 255))
    diff = ImageChops.difference(image, background).convert("L")
    bbox = diff.point(lambda value: 255 if value > 8 else 0).getbbox()
    if bbox:
        left, top, right, bottom = bbox
        bbox = (
            max(0, left - margin),
            max(0, top - margin),
            min(image.width, right + margin),
            min(image.height, bottom + margin),
        )
        image = image.crop(bbox)
    return np.asarray(image)


def draw_dot_item(ax: plt.Axes, x: float, y: float, text: str, color: str) -> None:
    ax.scatter(
        [x],
        [y],
        transform=ax.transAxes,
        s=13,
        color=color,
        edgecolor="white",
        linewidth=0.35,
        zorder=5,
    )
    ax.text(
        x + 0.027,
        y,
        text,
        transform=ax.transAxes,
        fontsize=5.05,
        va="center",
        color=COLORS["dark"],
    )


def draw_a(ax: plt.Axes, data: dict[str, pd.DataFrame], root: Path) -> None:
    title(ax, "a", "PTM parent sites on experimental McrA")
    ax.set_axis_off()
    structure = trim_white(
        root
        / "outputs/structure_renders_v02_editorial/Figure5a_1MRO_PTM_map_v02_editorial.png",
        margin=28,
    )
    image_ax = ax.inset_axes([0.005, 0.305, 0.995, 0.665])
    image_ax.imshow(structure, interpolation="lanczos")
    image_ax.set_axis_off()
    image_ax.set_zorder(0)
    ax.patch.set_alpha(0)
    ax.set_zorder(2)

    site_items = [
        ("MHS257 / H257", COLORS["near10"]),
        ("AGM271 / R271", COLORS["near10"]),
        ("MGN400 / Q400", COLORS["near10"]),
        ("GL3_445 / G445", COLORS["near10"]),
        ("DYA450 / D450", COLORS["near10"]),
        ("SMC452 / C452", COLORS["C452A"]),
    ]
    positions = [(0.01, 0.255), (0.34, 0.255), (0.67, 0.255), (0.01, 0.190), (0.34, 0.190), (0.67, 0.190)]
    for (label, color), (x, y) in zip(site_items, positions):
        draw_dot_item(ax, x, y, label, color)

    ptm = data["ptm"]
    invariant = int((ptm["all_haplotypes_variant"] == 0).sum())
    ax.text(0.01, 0.110, f"{invariant}/6 PTM parent residues invariant", transform=ax.transAxes, fontsize=5.65, color=COLORS["dark"])
    ax.text(0.01, 0.050, "SMC452: C in 66/69; A in 3 MCRII haplotypes", transform=ax.transAxes, fontsize=5.65, color=COLORS["C452A"])
    ax.text(0.67, 0.050, "F430 shown in teal", transform=ax.transAxes, fontsize=5.3, color=COLORS["teal"])


def ordered_matrix(data: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, list[str], list[str], np.ndarray]:
    annotations = data["annotations"].sort_values("display_order").reset_index(drop=True)
    sites = data["sites"].query("main_heatmap_include == True").sort_values("site_order")
    haps = annotations["haplotype_id"].tolist()
    labels = sites["display_label"].tolist()
    pivot = data["matrix"].pivot(index="haplotype_id", columns="display_label", values="residue_state")
    pivot = pivot.reindex(index=haps, columns=labels)
    state_codes = {
        "MCRI_signature": 0,
        "MCRII_signature": 1,
        "PTM_parent": 2,
        "PTM_variant": 3,
        "other": 4,
        "gap": 5,
    }
    values = pivot.apply(lambda column: column.map(state_codes)).astype(float).to_numpy()
    return annotations, haps, labels, values


def draw_b(ax: plt.Axes, data: dict[str, pd.DataFrame], _root: Path) -> None:
    title(ax, "b", "PTM-proximal variation across 69 McrA haplotypes")
    ax.set_axis_off()
    annotations, haplotypes, site_labels, values = ordered_matrix(data)
    n_rows, n_cols = values.shape

    legend = [
        Patch(facecolor=COLORS["MCRI"], edgecolor="none", label="MCRI signature"),
        Patch(facecolor=COLORS["MCRII"], edgecolor="none", label="MCRII signature"),
        Patch(facecolor=COLORS["parent"], edgecolor=COLORS["line"], linewidth=0.4, label="PTM parent"),
        Patch(facecolor=COLORS["C452A"], edgecolor="none", label="PTM variant"),
    ]
    ax.legend(
        handles=legend,
        loc="upper left",
        bbox_to_anchor=(-0.005, 0.970),
        ncol=2,
        frameon=False,
        handlelength=1.35,
        handleheight=0.90,
        columnspacing=1.15,
        labelspacing=0.40,
        borderaxespad=0,
    )

    heat = ax.inset_axes([0.075, 0.135, 0.845, 0.765])
    cmap = ListedColormap(
        [COLORS["MCRI"], COLORS["MCRII"], COLORS["parent"], COLORS["C452A"], COLORS["other"], "#FFFFFF"]
    )
    heat.imshow(values, aspect="auto", interpolation="nearest", cmap=cmap, vmin=-0.5, vmax=5.5)
    heat.set_xlim(-0.5, n_cols + 2.15)
    heat.set_ylim(n_rows - 0.5, -0.5)
    heat.set_xticks(np.arange(n_cols))
    heat.set_xticklabels(site_labels, rotation=90, ha="center", va="top")
    heat.tick_params(axis="x", length=0, pad=2.0)

    key_haps = set(annotations.loc[annotations["is_C452A"] | annotations["cultured_reference"], "haplotype_id"])
    key_haps.update(["MCRA_HAP0058", "MCRA_HAP0127", "MCRA_HAP0151"])
    positions = [index for index, hap in enumerate(haplotypes) if hap in key_haps]
    heat.set_yticks([])

    # Spread adjacent labels while retaining an explicit connector to the source row.
    display_positions: list[float] = []
    start = 0
    while start < len(positions):
        end = start + 1
        while end < len(positions) and positions[end] - positions[end - 1] < 1.45:
            end += 1
        group = positions[start:end]
        if len(group) == 1:
            display_positions.append(float(group[0]))
        else:
            center = float(np.mean(group))
            offsets = (np.arange(len(group)) - (len(group) - 1) / 2.0) * 1.42
            display_positions.extend((center + offsets).tolist())
        start = end
    for row, display_y in zip(positions, display_positions):
        heat.plot([-0.50, -0.64], [row, display_y], color="#8B9094", linewidth=0.32, clip_on=False)
        heat.text(
            -0.72,
            display_y,
            haplotypes[row].replace("MCRA_", ""),
            ha="right",
            va="center",
            fontsize=4.75,
            fontweight="bold" if bool(annotations.iloc[row]["is_C452A"]) else "normal",
            color=COLORS["dark"],
            clip_on=False,
        )

    # Hairline cell boundaries preserve the exact 69 x 17 matrix at print scale.
    heat.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    heat.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    heat.grid(which="minor", color="white", linewidth=0.18, alpha=0.82)
    heat.tick_params(which="minor", bottom=False, left=False)

    classes = annotations["paralog_class"].tolist()
    for row in range(1, n_rows):
        if classes[row] != classes[row - 1]:
            heat.axhline(row - 0.5, color="white", linewidth=1.55, zorder=8)
            heat.axhline(row - 0.5, color="#666B70", linewidth=0.35, zorder=9)
    neighborhoods = data["sites"].query("main_heatmap_include == True").sort_values("site_order")["nearest_PTM_site"].tolist()
    for column in range(1, n_cols):
        if neighborhoods[column] != neighborhoods[column - 1]:
            heat.axvline(column - 0.5, color="white", linewidth=1.35, zorder=8)

    class_colors = {
        "MCRI_LIKE": COLORS["MCRI"],
        "MCRII_MrtA_LIKE": COLORS["MCRII"],
        "MIXED_OR_UNRESOLVED": COLORS["mapped"],
    }
    quality_colors = {"HQ": "#30343B", "MQ": "#8C9297", "Below MQ": COLORS["below"], "Unknown": "#FFFFFF"}
    track_x = [n_cols + 0.15, n_cols + 0.80, n_cols + 1.45]
    for row, annotation in annotations.iterrows():
        heat.add_patch(Rectangle((track_x[0], row - 0.5), 0.38, 1.0, facecolor=class_colors.get(annotation["paralog_class"], "white"), edgecolor="white", linewidth=0.18))
        heat.add_patch(Rectangle((track_x[1], row - 0.5), 0.38, 1.0, facecolor=quality_colors.get(annotation["quality_label"], "white"), edgecolor="white", linewidth=0.18))
        heat.add_patch(Rectangle((track_x[2], row - 0.5), 0.38, 1.0, facecolor=COLORS["C452A"] if bool(annotation["is_C452A"]) else "white", edgecolor=COLORS["line"], linewidth=0.18))
    for x, label in zip(track_x, ["L", "Q", "A"]):
        heat.text(x + 0.19, -1.38, label, ha="center", va="bottom", fontsize=6.1, fontweight="bold", clip_on=False)
    for spine in heat.spines.values():
        spine.set_color("#757A7E")
        spine.set_linewidth(0.55)

    # Explicit side-track key; L, Q and A represent different data dimensions.
    y_key = 0.037
    ax.text(0.075, y_key + 0.030, "Side tracks", transform=ax.transAxes, fontsize=5.65, fontweight="bold", color=COLORS["dark"])
    key_items = [
        (0.220, "L", COLORS["MCRI"], "lineage"),
        (0.382, "Q", "#30343B", "genome quality"),
        (0.625, "A", COLORS["C452A"], "C452A"),
    ]
    for x, letter, color, label in key_items:
        ax.add_patch(Rectangle((x, y_key), 0.022, 0.022, transform=ax.transAxes, facecolor=color, edgecolor="none"))
        ax.text(x + 0.030, y_key + 0.011, f"{letter}  {label}", transform=ax.transAxes, fontsize=5.15, va="center", color=COLORS["dark"])
    ax.text(0.382, y_key - 0.020, "Q: HQ / MQ / <MQ", transform=ax.transAxes, fontsize=4.85, color=COLORS["mid"])


def draw_c(ax: plt.Axes, data: dict[str, pd.DataFrame], root: Path) -> None:
    title(ax, "c", "MCRI-MCRII fixed differences on McrA")
    ax.set_axis_off()
    fixed = data["fixed"]
    total = len(fixed)
    mapped = int(fixed["mapped_to_1MRO"].sum())
    near5 = int(fixed["within_5_columns_of_PTM"].sum())
    near10_only = int((fixed["within_10_columns_of_PTM"] & ~fixed["within_5_columns_of_PTM"]).sum())

    structure = trim_white(
        root
        / "outputs/structure_renders_v02_editorial/Figure5c_1MRO_fixed_differences_v02_editorial.png",
        margin=24,
    )
    image_ax = ax.inset_axes([0.25, 0.015, 0.75, 0.91])
    image_ax.imshow(structure, interpolation="lanczos")
    image_ax.set_axis_off()
    image_ax.set_zorder(0)
    ax.patch.set_alpha(0)
    ax.set_zorder(2)

    ax.text(
        0.012,
        0.885,
        f"{total} fixed differences\n{mapped} mapped to 1MRO",
        transform=ax.transAxes,
        fontsize=5.75,
        va="top",
        color=COLORS["dark"],
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=COLORS["line"], lw=0.55),
    )
    legend_items = [
        (COLORS["near5"], f"{near5} within +/-5 columns"),
        (COLORS["near10"], f"{near5 + near10_only} within +/-10 columns"),
        (COLORS["mapped"], "other mapped differences"),
    ]
    for index, (color, label) in enumerate(legend_items):
        y = 0.610 - index * 0.110
        ax.scatter([0.025], [y], transform=ax.transAxes, s=18, color=color, edgecolor="white", linewidth=0.35)
        ax.text(0.058, y, label, transform=ax.transAxes, fontsize=5.2, va="center", color=COLORS["dark"])


def evidence_card(
    ax: plt.Axes,
    x: float,
    y: float,
    width: float,
    height: float,
    tier: str,
    color: str,
    hap: str,
    completeness: float,
    contamination: float,
    status: str,
) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.010,rounding_size=0.014",
            facecolor="white",
            edgecolor=color,
            linewidth=0.85,
        )
    )
    badge_width = 0.067
    ax.add_patch(Rectangle((x, y), badge_width, height, facecolor=color, edgecolor="none"))
    ax.text(x + badge_width / 2, y + height / 2, tier, ha="center", va="center", fontsize=7.0, fontweight="bold", color="white")
    ax.text(x + 0.085, y + height * 0.72, hap, fontsize=5.9, fontweight="bold", va="center", color=COLORS["dark"])
    ax.text(x + 0.085, y + height * 0.43, f"{completeness:.1f}% comp.; {contamination:.1f}% cont.", fontsize=4.85, va="center", color=COLORS["mid"])
    ax.text(x + 0.085, y + height * 0.17, status, fontsize=4.85, va="center", color=color)


def draw_d(ax: plt.Axes, data: dict[str, pd.DataFrame], _root: Path) -> None:
    title(ax, "d", "C452A lineage and evidence hierarchy")
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    clade = data["clade"].iloc[0]
    evidence = data["evidence"].sort_values("checkm2_completeness", ascending=False)

    # Exact unrooted split shown as a compact topology, with support on the defining edge.
    trunk_x, split_x = 0.075, 0.225
    ys = [0.735, 0.500, 0.265]
    ax.plot([trunk_x, split_x], [0.50, 0.50], color=COLORS["dark"], lw=0.90)
    ax.plot([split_x, split_x], [ys[-1], ys[0]], color=COLORS["dark"], lw=0.90)
    for y, hap in zip(ys, ["HAP0021", "HAP0025", "HAP0054"]):
        ax.plot([split_x, 0.365], [y, y], color=COLORS["dark"], lw=0.90)
        ax.scatter([0.365], [y], s=24, color=COLORS["C452A"], edgecolor="white", linewidth=0.35, zorder=3)
        ax.text(0.395, y, hap, fontsize=5.85, va="center", color=COLORS["dark"])
    ax.text(0.050, 0.625, f"SH-aLRT {float(clade['SH_aLRT']):.1f}\nUFBoot {float(clade['UFBoot']):.0f}", fontsize=5.65, va="center", color=COLORS["dark"])
    ax.text(0.050, 0.105, "Exact unrooted split\nModerate support", fontsize=5.3, va="center", color=COLORS["mid"])

    tier_colors = {"A+": COLORS["C452A"], "B": "#9275AA", "C": "#B7A7C5"}
    status_map = {"A+": "raw-read validated", "B": "complete locus", "C": "fragmented locus"}
    card_y = {"A+": 0.655, "B": 0.410, "C": 0.165}
    for _, row in evidence.iterrows():
        tier = str(row["evidence_level"])
        evidence_card(
            ax,
            0.545,
            card_y[tier],
            0.430,
            0.190,
            tier,
            tier_colors[tier],
            str(row["haplotype_id"]).replace("MCRA_", ""),
            float(row["checkm2_completeness"]),
            float(row["checkm2_contamination"]),
            status_map[tier],
        )


def card(ax: plt.Axes, x: float, y: float, width: float, height: float, heading: str) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.012,rounding_size=0.015",
            facecolor="white",
            edgecolor="#BFC5CA",
            linewidth=0.70,
        )
    )
    ax.text(x + 0.025, y + height - 0.055, heading, fontsize=6.45, fontweight="bold", va="top", color=COLORS["dark"])


def bar(ax: plt.Axes, x: float, y: float, width: float, value: float, color: str, background: str = "#E9ECEE") -> None:
    ax.add_patch(Rectangle((x, y), width, 0.030, facecolor=background, edgecolor="none"))
    ax.add_patch(Rectangle((x, y), width * max(0.0, min(1.0, value)), 0.030, facecolor=color, edgecolor="none"))


def draw_e(ax: plt.Axes, data: dict[str, pd.DataFrame], _root: Path) -> None:
    title(ax, "e", "Raw reads and competitive remapping validate the HAP0021 C452A allele")
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    run = data["run"].iloc[0]
    competitive = dict(zip(data["competitive"]["metric"], data["competitive"]["value"]))
    kmer = data["kmer"]

    y0, height = 0.125, 0.755
    card(ax, 0.012, y0, 0.307, height, "Whole-contig support")
    card(ax, 0.346, y0, 0.307, height, "Allele and strand support")
    card(ax, 0.680, y0, 0.307, height, "Competitive specificity")

    ax.text(0.038, 0.745, "7,917 bp candidate contig", fontsize=5.65, color=COLORS["dark"])
    support_bars = [
        (0.625, "Contig breadth >=1x", float(run["whole_contig_breadth_1x"]), COLORS["MCRI"]),
        (0.505, "Contig breadth >=10x", float(run["whole_contig_breadth_10x"]), COLORS["teal"]),
        (0.385, "McrA gene breadth >=5x", float(run["gene_breadth_5x"]), COLORS["MCRII"]),
    ]
    for y, label, value, color in support_bars:
        ax.text(0.038, y + 0.040, label, fontsize=5.05, va="bottom", color=COLORS["dark"])
        bar(ax, 0.038, y, 0.225, value, color)
        ax.text(0.291, y + 0.015, f"{100 * value:.1f}%", fontsize=5.15, ha="right", va="center", color=COLORS["dark"])
    ax.text(0.038, 0.275, f"Mean depth {float(run['whole_contig_mean_depth']):.1f}x; median {float(run['whole_contig_median_depth']):.0f}x", fontsize=5.15, color=COLORS["dark"])
    ax.text(0.038, 0.205, f"Focal codon depth {int(run['focal_codon_depth_position_1'])}/{int(run['focal_codon_depth_position_2'])}/{int(run['focal_codon_depth_position_3'])}x", fontsize=5.05, color=COLORS["mid"])

    allele_bars = [
        (0.625, "Variant AGC", int(run["variant_codon_templates"]), COLORS["C452A"]),
        (0.505, "Canonical ACA", int(run["canonical_codon_templates"]), COLORS["mapped"]),
        (0.385, "Other codons", int(run["other_codon_templates"]), COLORS["mapped"]),
    ]
    for y, label, count, color in allele_bars:
        ax.text(0.372, y + 0.040, label, fontsize=5.10, va="bottom", color=COLORS["dark"])
        bar(ax, 0.372, y, 0.220, count / 31.0, color)
        ax.text(0.620, y + 0.015, str(count), fontsize=5.25, fontweight="bold", va="center", ha="right", color=COLORS["dark"])
    forward, reverse = int(run["variant_forward_templates"]), int(run["variant_reverse_templates"])
    total = forward + reverse
    ax.text(0.372, 0.300, "Orientation balance", fontsize=5.05, color=COLORS["dark"])
    ax.add_patch(Rectangle((0.372, 0.250), 0.220, 0.035, facecolor=COLORS["pale"], edgecolor="none"))
    ax.add_patch(Rectangle((0.372, 0.250), 0.220 * forward / total, 0.035, facecolor=COLORS["MCRI"], edgecolor="none"))
    ax.add_patch(Rectangle((0.372 + 0.220 * forward / total, 0.250), 0.220 * reverse / total, 0.035, facecolor=COLORS["MCRII"], edgecolor="none"))
    ax.text(0.372, 0.205, f"Forward {forward}", fontsize=4.95, color=COLORS["MCRI"])
    ax.text(0.592, 0.205, f"Reverse {reverse}", fontsize=4.95, color=COLORS["MCRII"], ha="right")

    specificity = [
        ("Candidate-only", int(float(competitive["focal_candidate_only_templates"])), COLORS["C452A"]),
        ("Unique best", int(float(competitive["focal_candidate_unique_best_templates"])), COLORS["teal"]),
        ("Tied/competitor", int(float(competitive["focal_tied_best_templates"]) + float(competitive["focal_competitor_best_templates"])), COLORS["mapped"]),
    ]
    for index, (label, count, color) in enumerate(specificity):
        y = 0.625 - index * 0.118
        ax.text(0.706, y + 0.040, label, fontsize=5.05, va="bottom", color=COLORS["dark"])
        bar(ax, 0.706, y, 0.205, count / 31.0, color)
        ax.text(0.951, y + 0.015, str(count), fontsize=5.20, fontweight="bold", va="center", ha="right", color=COLORS["dark"])
    ax.text(0.706, 0.305, "31/31 candidate-specific templates", fontsize=5.35, fontweight="bold", color=COLORS["C452A"])
    focal = kmer.loc[kmer["region"] == "focal_codon_overlapping_kmers"].sort_values("kmer_size")
    y = 0.245
    for _, row in focal.iterrows():
        ax.text(0.706, y, f"{int(row['kmer_size'])}-mer focal uniqueness", fontsize=4.95, va="center", color=COLORS["dark"])
        ax.text(0.951, y, f"{100 * float(row['unique_vs_competitors_fraction']):.0f}%", fontsize=5.15, fontweight="bold", ha="right", va="center", color=COLORS["teal"])
        y -= 0.065

    ax.text(
        0.012,
        0.035,
        "Evidence supports the genomic AGC codon and its contig assignment; PTM state and catalytic effect remain untested.",
        fontsize=5.35,
        color=COLORS["mid"],
        va="bottom",
    )


def load_data(root: Path) -> dict[str, pd.DataFrame]:
    source = root / "source_data"
    return {
        "ptm": pd.read_csv(source / "Figure5a_PTM_parent_site_conservation_v01.tsv", sep="\t"),
        "sites": pd.read_csv(source / "Figure5ab_selected_site_metadata_v01.tsv", sep="\t"),
        "annotations": pd.read_csv(source / "Figure5b_McrA69_haplotype_annotations_v01.tsv", sep="\t"),
        "matrix": pd.read_csv(source / "Figure5b_PTM_proximal_matrix_long_v01.tsv", sep="\t"),
        "fixed": pd.read_csv(source / "Figure5c_fixed_differences_structure_map_v01.tsv", sep="\t"),
        "evidence": pd.read_csv(source / "Figure5d_C452A_evidence_v01.tsv", sep="\t"),
        "clade": pd.read_csv(source / "Figure5d_C452A_clade_summary_v01.tsv", sep="\t"),
        "run": pd.read_csv(source / "Figure5e_raw_read_validation_summary_v01.tsv", sep="\t"),
        "competitive": pd.read_csv(source / "Figure5e_competitive_remap_summary_v01.tsv", sep="\t"),
        "kmer": pd.read_csv(source / "Figure5e_kmer_mappability_v01.tsv", sep="\t"),
    }


def assert_frozen_metrics(data: dict[str, pd.DataFrame]) -> list[tuple[str, str, str]]:
    checks: list[tuple[str, str, str]] = []

    def check(name: str, condition: bool, detail: str) -> None:
        if not condition:
            raise AssertionError(f"{name}: {detail}")
        checks.append((name, "PASS", detail))

    annotations = data["annotations"]
    class_counts = annotations["paralog_class"].value_counts().to_dict()
    check("haplotype_count", len(annotations) == 69, f"observed={len(annotations)}; expected=69")
    check("MCRI_count", class_counts.get("MCRI_LIKE", 0) == 49, f"observed={class_counts.get('MCRI_LIKE', 0)}; expected=49")
    check("MCRII_count", class_counts.get("MCRII_MrtA_LIKE", 0) == 14, f"observed={class_counts.get('MCRII_MrtA_LIKE', 0)}; expected=14")
    check("unresolved_count", class_counts.get("MIXED_OR_UNRESOLVED", 0) == 6, f"observed={class_counts.get('MIXED_OR_UNRESOLVED', 0)}; expected=6")
    check("heatmap_cells", len(data["matrix"]) == 1173, f"observed={len(data['matrix'])}; expected=1173")
    check("heatmap_sites", int(data["sites"]["main_heatmap_include"].sum()) == 17, f"observed={int(data['sites']['main_heatmap_include'].sum())}; expected=17")
    check("PTM_sites", len(data["ptm"]) == 6, f"observed={len(data['ptm'])}; expected=6")
    check("PTM_invariant", int((data["ptm"]["all_haplotypes_variant"] == 0).sum()) == 5, "observed=5; expected=5")
    check("C452A_haplotypes", int(annotations["is_C452A"].sum()) == 3, f"observed={int(annotations['is_C452A'].sum())}; expected=3")
    fixed = data["fixed"]
    check("fixed_differences", len(fixed) == 67, f"observed={len(fixed)}; expected=67")
    check("fixed_mapped", int(fixed["mapped_to_1MRO"].sum()) == 66, f"observed={int(fixed['mapped_to_1MRO'].sum())}; expected=66")
    check("fixed_near5", int(fixed["within_5_columns_of_PTM"].sum()) == 5, f"observed={int(fixed['within_5_columns_of_PTM'].sum())}; expected=5")
    check("fixed_near10", int(fixed["within_10_columns_of_PTM"].sum()) == 11, f"observed={int(fixed['within_10_columns_of_PTM'].sum())}; expected=11")
    clade = data["clade"].iloc[0]
    check("clade_support", float(clade["SH_aLRT"]) == 83.1 and float(clade["UFBoot"]) == 92.0, f"SH-aLRT={clade['SH_aLRT']}; UFBoot={clade['UFBoot']}")
    run = data["run"].iloc[0]
    check("raw_templates", int(run["variant_codon_templates"]) == 31 and int(run["canonical_codon_templates"]) == 0, f"variant={int(run['variant_codon_templates'])}; canonical={int(run['canonical_codon_templates'])}")
    competitive = dict(zip(data["competitive"]["metric"], data["competitive"]["value"]))
    check("competitive_specificity", int(float(competitive["focal_candidate_specific_templates"])) == 31, f"candidate_specific={int(float(competitive['focal_candidate_specific_templates']))}")
    return checks


def draw_main(data: dict[str, pd.DataFrame], root: Path) -> plt.Figure:
    fig = plt.figure(figsize=(7.48, 7.72), constrained_layout=False)
    grid = fig.add_gridspec(
        4,
        2,
        width_ratios=[0.455, 0.545],
        height_ratios=[0.290, 0.235, 0.190, 0.285],
        left=0.065,
        right=0.988,
        bottom=0.040,
        top=0.982,
        wspace=0.205,
        hspace=0.330,
    )
    axes = {
        "a": fig.add_subplot(grid[0, 0]),
        "b": fig.add_subplot(grid[0:3, 1]),
        "c": fig.add_subplot(grid[1, 0]),
        "d": fig.add_subplot(grid[2, 0]),
        "e": fig.add_subplot(grid[3, :]),
    }
    draw_a(axes["a"], data, root)
    draw_b(axes["b"], data, root)
    draw_c(axes["c"], data, root)
    draw_d(axes["d"], data, root)
    draw_e(axes["e"], data, root)

    # Restrained separators echo the panel architecture without carding sections.
    fig.canvas.draw()
    for upper, lower in [(axes["a"], axes["c"]), (axes["c"], axes["d"]), (axes["d"], axes["e"])]:
        y = (upper.get_position().y0 + lower.get_position().y1) / 2
        x0 = axes["a"].get_position().x0 - 0.010 if lower is not axes["e"] else 0.055
        x1 = axes["a"].get_position().x1 + 0.005 if lower is not axes["e"] else 0.988
        fig.add_artist(mpl.lines.Line2D([x0, x1], [y, y], transform=fig.transFigure, color="#D5D9DC", lw=0.55, zorder=20))
    return fig


def draw_panel(label: str, data: dict[str, pd.DataFrame], root: Path) -> plt.Figure:
    sizes = {"a": (3.55, 2.35), "b": (4.15, 5.95), "c": (3.55, 2.05), "d": (3.55, 1.78), "e": (7.35, 2.22)}
    fig = plt.figure(figsize=sizes[label], constrained_layout=False)
    margins = {
        "a": [0.105, 0.050, 0.985, 0.945],
        "b": [0.100, 0.025, 0.990, 0.975],
        "c": [0.105, 0.045, 0.985, 0.945],
        "d": [0.105, 0.045, 0.985, 0.940],
        "e": [0.055, 0.045, 0.990, 0.945],
    }
    left, bottom, right, top = margins[label]
    ax = fig.add_axes([left, bottom, right - left, top - bottom])
    {"a": draw_a, "b": draw_b, "c": draw_c, "d": draw_d, "e": draw_e}[label](ax, data, root)
    return fig


def save_figure(fig: plt.Figure, base: Path, png_dpi: int) -> None:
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
    outputs = root / "outputs"
    panels = outputs / "panels_v02_editorial"
    qa_dir = root / "QA"
    provenance = root / "provenance"
    panels.mkdir(parents=True, exist_ok=True)
    qa_dir.mkdir(parents=True, exist_ok=True)
    provenance.mkdir(parents=True, exist_ok=True)

    checks = assert_frozen_metrics(data)
    main = draw_main(data, root)
    main_base = outputs / STEM
    save_figure(main, main_base, 600)
    main.savefig(outputs / f"{STEM}_preview.png", dpi=180, facecolor="white")
    plt.close(main)

    for label in "abcde":
        panel = draw_panel(label, data, root)
        save_figure(panel, panels / f"Figure5_panel_{label}_{VERSION}", 600)
        plt.close(panel)

    expected = [
        main_base.with_suffix(extension) for extension in [".pdf", ".svg", ".png"]
    ] + [outputs / f"{STEM}_preview.png"]
    expected += [panels / f"Figure5_panel_{label}_{VERSION}{extension}" for label in "abcde" for extension in [".pdf", ".svg", ".png"]]
    for path in expected:
        if not path.exists() or path.stat().st_size == 0:
            raise AssertionError(f"missing or empty output: {path}")
    checks.append(("output_files", "PASS", f"observed={len(expected)}; expected=19"))

    with Image.open(main_base.with_suffix(".png")) as image:
        width, height = image.size
    if width < 4000 or height < 4000:
        raise AssertionError(f"main PNG below publication raster target: {width}x{height}")
    checks.append(("main_png_dimensions", "PASS", f"{width}x{height} pixels at 600 dpi"))

    svg_text = main_base.with_suffix(".svg").read_text(encoding="utf-8")
    forbidden = ["mcrDG fusion", "mcrDG_fusion"]
    present = [token for token in forbidden if token in svg_text]
    if present:
        raise AssertionError(f"forbidden unsupported label(s) in Figure 5: {present}")
    checks.append(("no_unsupported_fusion_claim", "PASS", "no fusion label rendered"))
    checks.append(("interpretation_guardrail", "PASS", "PTM state and catalytic effect explicitly remain untested"))

    qa = pd.DataFrame(checks, columns=["check", "status", "detail"])
    qa.to_csv(qa_dir / f"Figure5_{VERSION}_data_and_render_QA.tsv", sep="\t", index=False)

    manifest_rows = []
    for path in expected:
        manifest_rows.append(
            {
                "artifact": str(path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    pd.DataFrame(manifest_rows).to_csv(
        provenance / f"Figure5_{VERSION}_artifact_manifest.tsv",
        sep="\t",
        index=False,
    )


def main() -> None:
    args = parse_args()
    root = args.project_dir.resolve()
    setup_style()
    data = load_data(root)
    render_outputs(data, root)
    print(root / "outputs" / f"{STEM}_preview.png")


if __name__ == "__main__":
    main()
