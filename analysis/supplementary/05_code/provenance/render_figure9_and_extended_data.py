#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from PIL import Image


INK = "#1F2D35"
MUTED = "#65747C"
AXIS = "#77848A"
GRID = "#DDE4E7"
PALE = "#F3F5F6"
CONTROL = "#657780"
TREATED = "#C43D4B"
METAG = "#536F80"
METAT = "#008B73"
RATIO = "#7752A3"
ACTIVITY = "#2F73B7"
AMBER = "#D99A18"
FAIL = "#B8223A"
PASS = "#058C70"
BLUE = "#2E6EAF"

WEEKS = [4, 8, 12]
ENDPOINT_LABELS = {
    "S3_total_MCR_RNA_DNA_activity_index": "Total MCR RNA/DNA",
    "S4_all_samples_RNA_DNA_double_log2_ratio": "RNA/DNA double ratio",
    "S5_all_samples_metaG_log2_MCRII_MCRI": "metaG MCRII:MCRI",
    "S6_all_samples_metaT_log2_MCRII_MCRI": "metaT MCRII:MCRI",
}
ENDPOINT_COLORS = {
    "S3_total_MCR_RNA_DNA_activity_index": ACTIVITY,
    "S4_all_samples_RNA_DNA_double_log2_ratio": RATIO,
    "S5_all_samples_metaG_log2_MCRII_MCRI": METAG,
    "S6_all_samples_metaT_log2_MCRII_MCRI": METAT,
}


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.5,
            "axes.titlesize": 8.6,
            "axes.titleweight": "bold",
            "axes.labelsize": 7.5,
            "xtick.labelsize": 6.7,
            "ytick.labelsize": 6.7,
            "axes.linewidth": 0.7,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.13, y: float = 1.06) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=11.5,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="black",
        clip_on=False,
    )


def clean_axis(ax: plt.Axes, grid_axis: str = "y") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(AXIS)
    ax.grid(axis=grid_axis, color=GRID, lw=0.55, zorder=0)
    ax.set_axisbelow(True)


def as_bool(series: pd.Series) -> pd.Series:
    return series.astype(str).str.lower().isin(["true", "1", "pass", "yes"])


def sem(series: pd.Series) -> float:
    values = pd.to_numeric(series, errors="coerce").dropna()
    if len(values) < 2:
        return 0.0
    return float(values.std(ddof=1) / np.sqrt(len(values)))


def load_inputs(project: Path) -> dict[str, pd.DataFrame]:
    frozen = project / "inputs_frozen"
    return {
        "paired": pd.read_csv(frozen / "endpoints/PRJNA666417_paired_RNA_DNA_endpoints_v01.tsv", sep="\t"),
        "sample": pd.read_csv(frozen / "endpoints/sample_level_MCR_state_quantification_v01.tsv", sep="\t"),
        "aggregation_qa": pd.read_csv(frozen / "endpoints/in_vivo_marker_aggregation_QA_v01.tsv", sep="\t"),
        "estimability": pd.read_csv(frozen / "models/Pitta_endpoint_estimability_v01.tsv", sep="\t"),
        "permutations": pd.read_csv(frozen / "models/Pitta_exact_animal_label_permutations_v01.tsv", sep="\t"),
        "coefficients": pd.read_csv(frozen / "models/Pitta_mixed_model_coefficients_v01.tsv", sep="\t"),
        "contrasts": pd.read_csv(frozen / "models/Pitta_week_treatment_contrasts_v01.tsv", sep="\t"),
        "model_qa": pd.read_csv(frozen / "models/in_vivo_model_QA_v01.tsv", sep="\t"),
        "broad_metrics": pd.read_csv(frozen / "reference_validation/broad_marker_metrics_v01.tsv", sep="\t"),
        "fine_reference": pd.read_csv(frozen / "fine_state/reference_performance_v01.tsv", sep="\t"),
        "fine_depth": pd.read_csv(frozen / "fine_state/sample_depth_counts_v01.tsv", sep="\t"),
        "fine_matrix": pd.read_csv(frozen / "fine_state/paired_detectability_matrix_v01.tsv", sep="\t"),
        "fine_decisions": pd.read_csv(frozen / "fine_state/endpoint_decisions_v01.tsv", sep="\t"),
        "fine_detectability": pd.read_csv(frozen / "fine_state/detectability_summary_v01.tsv", sep="\t"),
    }


def build_gate_matrix(sample: pd.DataFrame, paired: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    order = (
        paired[["pair_id", "animal_id", "timepoint_week", "treatment", "treatment_binary"]]
        .drop_duplicates()
        .sort_values(["treatment_binary", "animal_id", "timepoint_week"])
    )
    indexed = sample.set_index(["pair_id", "assay"])
    paired_index = paired.set_index("pair_id")
    for record in order.itertuples(index=False):
        meta_g = indexed.loc[(record.pair_id, "metaG")]
        meta_t = indexed.loc[(record.pair_id, "metaT")]
        pair_row = paired_index.loc[record.pair_id]
        rows.append(
            {
                "pair_id": record.pair_id,
                "animal_id": record.animal_id,
                "week": int(record.timepoint_week),
                "treatment": record.treatment,
                "treatment_binary": int(record.treatment_binary),
                "metaG_MCRI": bool(meta_g["MCRI_quantifiable"]),
                "metaG_MCRII": bool(meta_g["MCRII_quantifiable"]),
                "metaT_MCRI": bool(meta_t["MCRI_quantifiable"]),
                "metaT_MCRII": bool(meta_t["MCRII_quantifiable"]),
                "paired_double_ratio": bool(pair_row["primary_double_ratio_quantifiable"]),
            }
        )
    return pd.DataFrame(rows)


def export_source_data(project: Path, data: dict[str, pd.DataFrame]) -> dict[str, Path]:
    source = project / "source_data"
    source.mkdir(parents=True, exist_ok=True)
    gate_matrix = build_gate_matrix(data["sample"], data["paired"])

    study = pd.DataFrame(
        [
            {
                "project": "PRJNA666417",
                "cohort": "Pitta2022 dairy longitudinal",
                "animals_control": 4,
                "animals_3NOP": 4,
                "dose_mg_kg_DM": 60,
                "weeks": "4,8,12",
                "paired_metaG_metaT_animal_weeks": 24,
                "broad_state_endpoint": "log2(MCRII:MCRI)",
                "primary_gate_status": "NOT_ESTIMABLE",
                "main_analysis_role": "all-sample sensitivity",
            }
        ]
    )
    resolution = pd.DataFrame(
        [
            {
                "inference_level": "Broad MCRI/MCRII",
                "reference_gate": "PASS",
                "Pitta_depth": "24 all-sample pairs; 5 strict double-ratio pairs",
                "article_use": "Sensitivity analysis",
            },
            {
                "inference_level": "Strict broad MCRI/MCRII",
                "reference_gate": "PASS",
                "Pitta_depth": "5 animal-weeks; 3 animals",
                "article_use": "Not estimable",
            },
            {
                "inference_level": "Genomic-context states",
                "reference_gate": "No inferential class",
                "Pitta_depth": "Uneven",
                "article_use": "Detectability audit only",
            },
            {
                "inference_level": "Six receptor-linked states",
                "reference_gate": "0/6 inferential classes",
                "Pitta_depth": "Uneven; several 0/24 paired",
                "article_use": "No treatment model",
            },
            {
                "inference_level": "C452A allele",
                "reference_gate": "Not LOCO-testable",
                "Pitta_depth": "0/24 paired",
                "article_use": "Detection-limit audit only",
            },
        ]
    )

    outputs = {
        "Figure9a_study_design_v01.tsv": study,
        "Figure9bcd_animal_trajectories_v01.tsv": data["paired"],
        "Figure9e_week_specific_contrasts_v01.tsv": data["contrasts"],
        "Figure9e_exact_animal_label_tests_v01.tsv": data["permutations"],
        "Figure9f_inference_resolution_v01.tsv": resolution,
        "ExtendedData11a_broad_marker_performance_v01.tsv": data["broad_metrics"],
        "ExtendedData11bc_sample_quantification_v01.tsv": data["sample"],
        "ExtendedData11d_animal_week_gate_matrix_v01.tsv": gate_matrix,
        "ExtendedData11e_endpoint_estimability_v01.tsv": data["estimability"],
        "ExtendedData11f_week_contrasts_v01.tsv": data["contrasts"],
        "ExtendedData11g_exact_animal_label_tests_v01.tsv": data["permutations"],
        "ExtendedData11h_model_QA_v01.tsv": data["model_qa"],
        "ExtendedData12a_fine_state_reference_performance_v01.tsv": data["fine_reference"],
        "ExtendedData12b_fine_state_depth_counts_v01.tsv": data["fine_depth"],
        "ExtendedData12c_fine_state_detectability_matrix_v01.tsv": data["fine_matrix"],
        "ExtendedData12d_fine_state_endpoint_decisions_v01.tsv": data["fine_decisions"],
    }

    paths: dict[str, Path] = {}
    for name, frame in outputs.items():
        path = source / name
        frame.to_csv(path, sep="\t", index=False)
        paths[name] = path

    index_rows = []
    for name, path in sorted(paths.items()):
        index_rows.append(
            {
                "file": name,
                "rows": len(pd.read_csv(path, sep="\t")),
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    index = source / "SOURCE_DATA_INDEX_v01.tsv"
    pd.DataFrame(index_rows).to_csv(index, sep="\t", index=False)
    paths[index.name] = index
    data["gate_matrix"] = gate_matrix
    data["resolution"] = resolution
    return paths


def draw_study_design(ax: plt.Axes) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_tag(ax, "a", x=-0.025, y=0.98)
    ax.text(0.03, 0.97, "Independent paired in vivo test of broad MCR-state response", fontsize=9.2, fontweight="bold", color=INK, va="top")

    groups = [
        (0.25, CONTROL, "Control", "n = 4 animals"),
        (0.55, TREATED, "3-NOP", r"60 mg kg$^{-1}$ DM; n = 4"),
    ]
    for y, color, label, detail in groups:
        for idx in range(4):
            ax.add_patch(Circle((0.075 + idx * 0.025, y + 0.045), 0.008, fc=color, ec="white", lw=0.4))
        ax.text(0.19, y + 0.045, label, fontsize=7.1, fontweight="bold", color=color, va="center")
        ax.text(0.19, y - 0.01, detail, fontsize=5.8, color=MUTED, va="center")

    x_positions = [0.42, 0.58, 0.74]
    ax.plot([x_positions[0], x_positions[-1]], [0.47, 0.47], color=AXIS, lw=1.0)
    for x, week in zip(x_positions, WEEKS):
        ax.scatter(x, 0.47, s=22, color=INK, edgecolor="white", lw=0.5, zorder=3)
        ax.text(x, 0.69, f"Week {week}", ha="center", va="center", fontsize=6.3, fontweight="bold", color=INK)
        ax.add_patch(Rectangle((x - 0.033, 0.28), 0.066, 0.075, fc="#EAF1F6", ec=BLUE, lw=0.7))
        ax.add_patch(Rectangle((x - 0.033, 0.18), 0.066, 0.075, fc="#E8F4F1", ec=METAT, lw=0.7))
        ax.text(x, 0.318, "metaG", ha="center", va="center", fontsize=5.3, color=BLUE, fontweight="bold")
        ax.text(x, 0.218, "metaT", ha="center", va="center", fontsize=5.3, color=METAT, fontweight="bold")
    ax.text(0.58, 0.10, "24 paired DNA/RNA animal-week profiles", ha="center", va="center", fontsize=6.0, color=MUTED)

    ax.plot([0.81, 0.81], [0.11, 0.77], color=GRID, lw=0.8)
    ax.text(0.83, 0.74, "Competitive read\nrecruitment", fontsize=5.9, fontweight="bold", color=INK, va="top", linespacing=1.05)
    ax.text(0.83, 0.50, "MCRI", fontsize=6.8, fontweight="bold", color=BLUE, va="center")
    ax.text(0.88, 0.50, "vs", fontsize=5.4, color=MUTED, va="center")
    ax.text(0.91, 0.50, "MCRII", fontsize=6.8, fontweight="bold", color=AMBER, va="center")
    ax.text(0.83, 0.36, r"log$_2$(MCRII:MCRI)", fontsize=6.2, color=INK, va="center")
    ax.text(0.83, 0.23, "DNA, RNA and RNA/DNA", fontsize=5.5, color=MUTED, va="center")
    ax.text(0.83, 0.12, "PRJNA666417", fontsize=5.5, color=MUTED, va="center")


def trajectory_panel(
    ax: plt.Axes,
    paired: pd.DataFrame,
    response: str,
    strict_column: str,
    title: str,
    ylabel: str,
    letter: str,
    ylim: tuple[float, float],
    legend: bool = False,
) -> None:
    animal_offsets = [-0.045, -0.015, 0.015, 0.045]
    treatment_offsets = {"Control": -0.09, "3-NOP": 0.09}
    treatment_colors = {"Control": CONTROL, "3-NOP": TREATED}

    for treatment in ["Control", "3-NOP"]:
        subset = paired.loc[paired["treatment"].eq(treatment)].copy()
        color = treatment_colors[treatment]
        animals = sorted(subset["animal_id"].astype(str).unique())
        for animal, animal_offset in zip(animals, animal_offsets):
            animal_data = subset.loc[subset["animal_id"].astype(str).eq(animal)].sort_values("timepoint_week")
            x = animal_data["timepoint_week"].to_numpy(dtype=float) + treatment_offsets[treatment] + animal_offset
            y = pd.to_numeric(animal_data[response], errors="coerce").to_numpy(dtype=float)
            strict = as_bool(animal_data[strict_column]).to_numpy()
            ax.plot(x, y, color=color, alpha=0.24, lw=0.75, zorder=1)
            ax.scatter(x[strict], y[strict], s=14, color=color, alpha=0.72, edgecolor="white", lw=0.35, zorder=3)
            ax.scatter(x[~strict], y[~strict], s=16, facecolor="white", edgecolor=color, alpha=0.80, lw=0.75, zorder=3)

        summary = subset.groupby("timepoint_week")[response].agg(["mean", sem]).reset_index()
        x = summary["timepoint_week"].to_numpy(dtype=float) + treatment_offsets[treatment]
        ax.errorbar(
            x,
            summary["mean"],
            yerr=summary["sem"],
            color=color,
            lw=1.8,
            marker="o",
            ms=4.4,
            capsize=2.3,
            markeredgecolor="white",
            markeredgewidth=0.45,
            zorder=5,
        )

    ax.set_xticks(WEEKS)
    ax.set_xlim(3.25, 12.75)
    ax.set_ylim(*ylim)
    ax.set_xlabel("Week")
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", color=INK, pad=27 if legend else 7)
    panel_tag(ax, letter, y=1.14 if legend else 1.06)
    clean_axis(ax, "both")
    if legend:
        handles = [
            Line2D([0], [0], color=CONTROL, marker="o", lw=1.5, ms=4, label="Control"),
            Line2D([0], [0], color=TREATED, marker="o", lw=1.5, ms=4, label="3-NOP"),
            Line2D([0], [0], color=MUTED, marker="o", markerfacecolor=MUTED, lw=0, ms=4, label="Strict gate"),
            Line2D([0], [0], color=MUTED, marker="o", markerfacecolor="white", lw=0, ms=4, label="Below gate"),
        ]
        ax.legend(handles=handles, frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.005), fontsize=5.5, borderaxespad=0, columnspacing=0.9, handletextpad=0.35)


def main_forest(ax: plt.Axes, contrasts: pd.DataFrame, permutations: pd.DataFrame) -> None:
    endpoints = [
        "S6_all_samples_metaT_log2_MCRII_MCRI",
        "S4_all_samples_RNA_DNA_double_log2_ratio",
        "S5_all_samples_metaG_log2_MCRII_MCRI",
    ]
    rows = []
    y = 8.0
    group_centers = {}
    for endpoint in endpoints:
        endpoint_rows = contrasts.loc[contrasts["endpoint"].eq(endpoint)].sort_values("week")
        ys = []
        for record in endpoint_rows.itertuples(index=False):
            rows.append((endpoint, record, y))
            ys.append(y)
            y -= 0.78
        group_centers[endpoint] = float(np.mean(ys))
        y -= 0.36

    for endpoint, record, ypos in rows:
        estimate = float(record.treatment_minus_control)
        low = float(record.CI95_low)
        high = float(record.CI95_high)
        color = ENDPOINT_COLORS[endpoint]
        ax.errorbar(
            estimate,
            ypos,
            xerr=[[estimate - low], [high - estimate]],
            fmt="o",
            color=color,
            ecolor=color,
            ms=4.0,
            lw=1.1,
            capsize=2.0,
            markeredgecolor="white",
            markeredgewidth=0.4,
            zorder=3,
        )
    ax.axvline(0, color=AXIS, lw=0.85, ls=(0, (4, 3)))
    ax.set_xlim(-2.65, 0.62)
    ax.set_ylim(-0.35, 8.55)
    ax.set_yticks([row[2] for row in rows], [f"W{int(row[1].week)}" for row in rows])
    ax.set_xlabel(r"3-NOP - control effect (log$_2$ scale)")
    ax.set_title("Treatment effects concentrate at the transcriptional layer", loc="left", color=INK, pad=7)
    panel_tag(ax, "e", x=-0.16)
    clean_axis(ax, "x")

    pvalues = permutations.set_index("endpoint")["overall_exact_p"]
    for endpoint in endpoints:
        center = group_centers[endpoint]
        ax.text(-2.60, center + 0.93, ENDPOINT_LABELS[endpoint], color=ENDPOINT_COLORS[endpoint], fontsize=6.2, fontweight="bold", va="bottom")
        ax.text(0.58, center + 0.93, f"exact P = {float(pvalues[endpoint]):.3f}", color=MUTED, fontsize=5.3, ha="right", va="bottom")
    ax.text(0.98, 0.02, "95% animal-cluster-robust CI", transform=ax.transAxes, fontsize=5.1, color=MUTED, ha="right", va="bottom")


def cross_scale_panel(ax: plt.Axes) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_tag(ax, "f", x=-0.025, y=0.98)
    ax.text(0.03, 0.97, "Cross-scale correspondence and inference boundary", fontsize=8.9, fontweight="bold", color=INK, va="top")

    columns = [
        (0.16, BLUE, "Population MCR states", "MCRI/MCRII; genomic contexts\nMcrA haplotypes"),
        (0.50, AMBER, "Receptor mechanisms", "Pocket access; 3-NOP geometry\n100-ns pose dynamics"),
        (0.84, PASS, "Independent in vivo response", "metaG representation\nmetaT/DNA transcription"),
    ]
    for x, color, title, body in columns:
        ax.plot([x - 0.12, x + 0.12], [0.67, 0.67], color=color, lw=3.0, solid_capstyle="butt")
        ax.text(x, 0.60, title, fontsize=6.7, fontweight="bold", color=INK, ha="center", va="top")
        ax.text(x, 0.43, body, fontsize=5.8, color=MUTED, ha="center", va="top", linespacing=1.35)
    for start, end in [(0.28, 0.38), (0.62, 0.72)]:
        ax.plot([start, end], [0.53, 0.53], color=AXIS, lw=1.1, ls=(0, (4, 3)))

    ax.text(0.16, 0.12, "SUPPORTED", fontsize=5.3, color=PASS, fontweight="bold", ha="left")
    ax.text(0.25, 0.12, "Broad MCRI/MCRII transcriptional-state shift in the all-sample sensitivity analysis", fontsize=5.6, color=INK, ha="left")
    ax.text(0.16, 0.02, "NOT RESOLVED", fontsize=5.3, color=FAIL, fontweight="bold", ha="left")
    ax.text(0.28, 0.02, "C452A, paired/only context, or receptor-specific in vivo effects; no causal direction is asserted", fontsize=5.6, color=INK, ha="left")


def save_figure(fig: plt.Figure, stem: Path, dpi: int = 600) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=dpi, facecolor="white")
    fig.savefig(stem.with_suffix(".tiff"), dpi=300, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})


def save_panel_crops(fig: plt.Figure, panel_axes: dict[str, list[plt.Axes]], out_dir: Path, prefix: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for letter, axes in panel_axes.items():
        boxes = [axis.get_tightbbox(renderer) for axis in axes]
        bbox = Bbox.union(boxes).expanded(1.04, 1.08)
        bbox_inches = bbox.transformed(fig.dpi_scale_trans.inverted())
        for suffix, kwargs in [
            ("pdf", {}),
            ("svg", {}),
            ("png", {"dpi": 500}),
        ]:
            fig.savefig(
                out_dir / f"{prefix}_panel_{letter}_v01.{suffix}",
                bbox_inches=bbox_inches,
                pad_inches=0.025,
                facecolor="white",
                **kwargs,
            )


def render_main_figure(project: Path, data: dict[str, pd.DataFrame]) -> tuple[Path, dict[str, list[plt.Axes]]]:
    fig = plt.figure(figsize=(7.35, 8.8), facecolor="white")
    grid = fig.add_gridspec(
        4,
        12,
        left=0.085,
        right=0.982,
        bottom=0.062,
        top=0.985,
        height_ratios=[0.86, 1.25, 1.42, 0.92],
        hspace=0.62,
        wspace=0.78,
    )
    ax_a = fig.add_subplot(grid[0, :])
    ax_b = fig.add_subplot(grid[1, :6])
    ax_c = fig.add_subplot(grid[1, 6:])
    ax_d = fig.add_subplot(grid[2, :5])
    ax_e = fig.add_subplot(grid[2, 5:])
    ax_f = fig.add_subplot(grid[3, :])

    draw_study_design(ax_a)
    trajectory_panel(
        ax_b,
        data["paired"],
        "metaG_log2_MCRII_MCRI",
        "metaG_ratio_quantifiable",
        "Community DNA state changes modestly",
        r"metaG log$_2$(MCRII:MCRI)",
        "b",
        (-5.85, -3.95),
        True,
    )
    trajectory_panel(
        ax_c,
        data["paired"],
        "metaT_log2_MCRII_MCRI",
        "metaT_ratio_quantifiable",
        "Transcriptional state separates under 3-NOP",
        r"metaT log$_2$(MCRII:MCRI)",
        "c",
        (-7.85, -4.25),
        False,
    )
    trajectory_panel(
        ax_d,
        data["paired"],
        "RNA_DNA_MCRII_MCRI_double_log2_ratio",
        "primary_double_ratio_quantifiable",
        "DNA-normalized transcriptional state",
        r"RNA/DNA double log$_2$ ratio",
        "d",
        (-3.05, -0.05),
        False,
    )
    main_forest(ax_e, data["contrasts"], data["permutations"])
    cross_scale_panel(ax_f)

    fig.text(
        0.085,
        0.018,
        "Open symbols are below the frozen strict breadth/depth gate and enter only the preregistered all-sample sensitivity analysis. "
        "The strict primary endpoint was not estimable (5 animal-weeks, 3 animals).\n"
        "Effects are compositional state contrasts, not absolute abundance, binding, or causality.",
        fontsize=5.1,
        color=MUTED,
        ha="left",
        va="bottom",
    )
    stem = project / "outputs/Figure9_3NOP_broad_MCR_state_response_in_vivo_v01"
    save_figure(fig, stem)
    panel_axes = {"a": [ax_a], "b": [ax_b], "c": [ax_c], "d": [ax_d], "e": [ax_e], "f": [ax_f]}
    save_panel_crops(fig, panel_axes, project / "outputs/panels", "Figure9")
    fig.savefig(project / "outputs/Figure9_3NOP_broad_MCR_state_response_in_vivo_v01_preview.png", dpi=180, facecolor="white")
    plt.close(fig)
    return stem, panel_axes


def broad_marker_panel(ax: plt.Axes, metrics: pd.DataFrame) -> None:
    plot = metrics.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    colors = [BLUE if group == "MCRI" else AMBER if group == "MCRII" else CONTROL for group in plot["group"]]
    for idx, row in plot.iterrows():
        gate = float(row["gate"])
        value = float(row["value"])
        ax.plot([gate, 1.0], [idx, idx], color="#C8D1D5", lw=5.2, solid_capstyle="round", zorder=1)
        ax.scatter(value, idx, s=42, color=colors[idx], edgecolor="white", lw=0.6, zorder=3)
        ax.text(min(value + 0.010, 1.014), idx, f"{value:.3f}", fontsize=5.8, color=INK, va="center")
    ax.set_yticks(y, plot["metric"])
    ax.set_xlim(0.78, 1.035)
    ax.set_xticks([0.80, 0.90, 1.00])
    ax.set_xlabel("Held-out performance")
    ax.set_title("Broad MCRI/MCRII reference passes frozen gates", loc="left", color=INK, pad=7)
    panel_tag(ax, "a")
    clean_axis(ax, "x")


def total_recruitment_panel(ax: plt.Axes, sample: pd.DataFrame) -> None:
    categories = [("metaG", "Control"), ("metaG", "3-NOP"), ("metaT", "Control"), ("metaT", "3-NOP")]
    rng = np.random.default_rng(20260817)
    for idx, (assay, treatment) in enumerate(categories):
        subset = sample.loc[sample["assay"].eq(assay) & sample["treatment"].eq(treatment)]
        values = np.log10(pd.to_numeric(subset["total_MCR_CPM"], errors="coerce").to_numpy())
        jitter = rng.uniform(-0.10, 0.10, size=len(values))
        color = TREATED if treatment == "3-NOP" else CONTROL
        ax.scatter(np.full(len(values), idx) + jitter, values, s=15, color=color, alpha=0.64, edgecolor="white", lw=0.35, zorder=2)
        mean = float(np.mean(values))
        error = float(np.std(values, ddof=1) / np.sqrt(len(values)))
        ax.errorbar(idx, mean, yerr=error, color=INK, marker="_", ms=12, capsize=2.2, lw=1.1, zorder=4)
    ax.set_xticks(range(4), ["metaG\ncontrol", "metaG\n3-NOP", "metaT\ncontrol", "metaT\n3-NOP"])
    ax.set_ylabel(r"log$_{10}$(total MCR CPM)")
    ax.set_title("Total MCR recruitment remains measurable", loc="left", color=INK, pad=7)
    panel_tag(ax, "b")
    clean_axis(ax, "y")


def breadth_panel(ax: plt.Axes, sample: pd.DataFrame) -> None:
    categories = [
        ("metaG", "MCRI", "MCRI_best_locus_marker_breadth"),
        ("metaG", "MCRII", "MCRII_best_locus_marker_breadth"),
        ("metaT", "MCRI", "MCRI_best_locus_marker_breadth"),
        ("metaT", "MCRII", "MCRII_best_locus_marker_breadth"),
    ]
    rng = np.random.default_rng(20260818)
    for idx, (assay, label, column) in enumerate(categories):
        for treatment, offset, color in [("Control", -0.07, CONTROL), ("3-NOP", 0.07, TREATED)]:
            subset = sample.loc[sample["assay"].eq(assay) & sample["treatment"].eq(treatment)]
            values = pd.to_numeric(subset[column], errors="coerce").to_numpy()
            jitter = rng.uniform(-0.035, 0.035, size=len(values))
            ax.scatter(idx + offset + jitter, values, s=13, color=color, alpha=0.62, edgecolor="white", lw=0.3)
    ax.axhline(0.5, color=AMBER, lw=0.9, ls="--")
    ax.text(3.42, 0.515, "breadth gate", fontsize=5.2, color=AMBER, ha="right", va="bottom")
    ax.set_xticks(range(4), ["MCRI", "MCRII", "MCRI", "MCRII"])
    ax.text(0.5, -0.19, "metaG", transform=ax.get_xaxis_transform(), fontsize=5.8, color=MUTED, ha="center", fontweight="bold")
    ax.text(2.5, -0.19, "metaT", transform=ax.get_xaxis_transform(), fontsize=5.8, color=MUTED, ha="center", fontweight="bold")
    ax.set_ylim(-0.03, 1.05)
    ax.set_ylabel("Best-locus marker breadth")
    ax.set_title("MCRII breadth limits strict ratios", loc="left", color=INK, pad=26)
    panel_tag(ax, "c", y=1.14)
    clean_axis(ax, "y")
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=CONTROL, markeredgecolor="white", label="Control"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=TREATED, markeredgecolor="white", label="3-NOP"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=5.4, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.005), borderaxespad=0)


def gate_matrix_panel(ax: plt.Axes, matrix: pd.DataFrame) -> None:
    columns = ["metaG_MCRI", "metaG_MCRII", "metaT_MCRI", "metaT_MCRII", "paired_double_ratio"]
    values = matrix[columns].astype(int).to_numpy()
    cmap = ListedColormap(["#EEF1F2", PASS])
    ax.imshow(values, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(columns)), ["metaG\nMCRI", "metaG\nMCRII", "metaT\nMCRI", "metaT\nMCRII", "paired\ndouble ratio"])
    labels = [f"{row.animal_id} W{int(row.week)}" for row in matrix.itertuples(index=False)]
    ax.set_yticks(np.arange(len(matrix)), labels, fontsize=4.5)
    for tick, treatment in zip(ax.get_yticklabels(), matrix["treatment"]):
        tick.set_color(TREATED if treatment == "3-NOP" else CONTROL)
    ax.set_title("Animal-week strict-gate matrix", loc="left", color=INK, pad=7)
    panel_tag(ax, "d", x=-0.10)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.axhline(11.5, color="white", lw=1.4)


def estimability_panel(ax: plt.Axes, estimability: pd.DataFrame) -> None:
    plot = estimability.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    colors = [PASS if status == "ESTIMABLE" else FAIL for status in plot["status"]]
    labels = [
        "all metaT ratio",
        "all metaG ratio",
        "all ratio RNA/DNA",
        "all total RNA/DNA",
        "strict metaT ratio",
        "strict metaG ratio",
        "strict ratio RNA/DNA",
    ]
    ax.barh(y, plot["n_rows"], color=colors, height=0.60)
    ax.axvline(16, color=AXIS, lw=0.8, ls=(0, (4, 3)))
    for idx, row in plot.iterrows():
        ax.text(float(row["n_rows"]) + 0.35, idx, f"{int(row['n_rows'])} cells / {int(row['n_animals'])} animals", fontsize=5.2, color=INK, va="center")
    ax.set_yticks(y, labels)
    ax.set_xlim(0, 29)
    ax.set_xlabel("Animal-week cells")
    ax.set_title("Frozen estimability gate", loc="left", color=INK, pad=7)
    panel_tag(ax, "e")
    clean_axis(ax, "x")
    ax.text(16.25, 6.45, "minimum n = 16", fontsize=5.0, color=MUTED, va="bottom")


def full_forest_panel(ax: plt.Axes, contrasts: pd.DataFrame) -> None:
    endpoint_order = [
        "S3_total_MCR_RNA_DNA_activity_index",
        "S4_all_samples_RNA_DNA_double_log2_ratio",
        "S5_all_samples_metaG_log2_MCRII_MCRI",
        "S6_all_samples_metaT_log2_MCRII_MCRI",
    ]
    rows = []
    y = 11.0
    for endpoint in endpoint_order:
        for record in contrasts.loc[contrasts["endpoint"].eq(endpoint)].sort_values("week").itertuples(index=False):
            rows.append((endpoint, record, y))
            y -= 0.70
        y -= 0.22
    for endpoint, record, ypos in rows:
        estimate = float(record.treatment_minus_control)
        low = float(record.CI95_low)
        high = float(record.CI95_high)
        color = ENDPOINT_COLORS[endpoint]
        ax.errorbar(estimate, ypos, xerr=[[estimate - low], [high - estimate]], fmt="o", color=color, ecolor=color, ms=3.5, lw=1.0, capsize=1.8)
    ax.axvline(0, color=AXIS, lw=0.8, ls=(0, (4, 3)))
    ax.set_xlim(-2.65, 1.25)
    ax.set_ylim(-0.2, 11.5)
    ax.set_yticks([row[2] for row in rows], [f"{ENDPOINT_LABELS[row[0]]} W{int(row[1].week)}" for row in rows], fontsize=5.1)
    ax.set_xlabel(r"3-NOP - control effect (log$_2$ scale)")
    ax.set_title("All-sample sensitivity contrasts", loc="left", color=INK, pad=7)
    panel_tag(ax, "f", x=-0.19)
    clean_axis(ax, "x")


def exact_p_panel(ax: plt.Axes, permutations: pd.DataFrame) -> None:
    order = [
        "S3_total_MCR_RNA_DNA_activity_index",
        "S4_all_samples_RNA_DNA_double_log2_ratio",
        "S5_all_samples_metaG_log2_MCRII_MCRI",
        "S6_all_samples_metaT_log2_MCRII_MCRI",
    ]
    plot = permutations.set_index("endpoint").loc[order].reset_index()
    x = np.arange(len(plot))
    colors = [ENDPOINT_COLORS[value] for value in plot["endpoint"]]
    for idx, row in plot.iterrows():
        color = colors[idx]
        ax.scatter(idx - 0.08, float(row["overall_exact_p"]), s=34, color=color, edgecolor="white", lw=0.5, zorder=3)
        ax.scatter(idx + 0.08, float(row["interaction_exact_p"]), s=34, facecolor="white", edgecolor=color, lw=1.0, zorder=3)
        ax.text(idx - 0.08, float(row["overall_exact_p"]) + 0.026, f"{float(row['overall_exact_p']):.3f}", fontsize=4.9, color=color, ha="center")
    ax.axhline(0.05, color=AXIS, lw=0.8, ls="--")
    ax.set_ylim(0, 0.70)
    ax.set_xticks(x, ["total\nRNA/DNA", "ratio\nRNA/DNA", "metaG\nratio", "metaT\nratio"])
    ax.set_ylabel("Exact P")
    ax.set_title("Exhaustive animal-label tests", loc="left", color=INK, pad=7)
    panel_tag(ax, "g")
    clean_axis(ax, "y")
    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PASS, markeredgecolor="white", label="overall"),
        Line2D([0], [0], marker="o", color=PASS, markerfacecolor="white", lw=0, label="treatment x week"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=5.3, loc="upper left")
    ax.text(0.99, 0.02, "70 possible 4-of-8 allocations", transform=ax.transAxes, fontsize=5.0, color=MUTED, ha="right")


def model_boundary_panel(ax: plt.Axes) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_tag(ax, "h", x=-0.04, y=0.98)
    ax.text(0.04, 0.97, "Interpretation hierarchy", fontsize=8.6, fontweight="bold", color=INK, va="top")
    rows = [
        (0.77, PASS, "Broad reference", "Precision, recall and decoy gates passed"),
        (0.56, FAIL, "Strict primary", "5 cells / 3 animals; not estimable"),
        (0.35, AMBER, "All-sample models", "24 cells / 8 animals; sensitivity only"),
        (0.14, FAIL, "Fine MCR states", "0 inferential classes; no treatment model"),
    ]
    for y, color, title, detail in rows:
        ax.plot([0.07, 0.07], [y - 0.065, y + 0.065], color=color, lw=4.5, solid_capstyle="butt")
        ax.text(0.12, y + 0.027, title, fontsize=6.2, color=INK, fontweight="bold", va="center")
        ax.text(0.12, y - 0.033, detail, fontsize=5.3, color=MUTED, va="center")


def render_extended_data_11(project: Path, data: dict[str, pd.DataFrame]) -> Path:
    fig = plt.figure(figsize=(7.35, 9.35), facecolor="white")
    fig.text(0.065, 0.985, "Pitta marker recruitment, estimability and sensitivity-model diagnostics", fontsize=10.6, fontweight="bold", color=INK, va="top")
    grid = fig.add_gridspec(4, 2, left=0.155, right=0.982, bottom=0.070, top=0.935, hspace=0.66, wspace=0.50, height_ratios=[0.95, 1.25, 1.20, 1.02])
    axes = {letter: fig.add_subplot(grid[idx // 2, idx % 2]) for idx, letter in enumerate("abcdefgh")}
    broad_marker_panel(axes["a"], data["broad_metrics"])
    total_recruitment_panel(axes["b"], data["sample"])
    breadth_panel(axes["c"], data["sample"])
    gate_matrix_panel(axes["d"], data["gate_matrix"])
    estimability_panel(axes["e"], data["estimability"])
    full_forest_panel(axes["f"], data["contrasts"])
    exact_p_panel(axes["g"], data["permutations"])
    model_boundary_panel(axes["h"])
    fig.text(
        0.155,
        0.012,
        "The broad reference was tested on 45,656 MCR fragments and 5,000 non-MCR decoys. CPM denotes assigned read pairs per million observed pairs.\n"
        "Strict class quantification required >=20 assigned pairs and >=0.50 best-locus marker breadth. Exact tests preserve the animal as the biological replicate.\n"
        "Confidence intervals are animal-cluster-robust model intervals; mixed models were replaced after singular random-effect covariance.",
        fontsize=4.8,
        color=MUTED,
        ha="left",
        va="bottom",
        linespacing=1.22,
    )
    stem = project / "outputs/ExtendedData11_Pitta_recruitment_estimability_and_model_QA_v01"
    save_figure(fig, stem)
    save_panel_crops(fig, {letter: [axis] for letter, axis in axes.items()}, project / "outputs/extended_panels/ExtendedData11", "ExtendedData11")
    fig.savefig(project / "outputs/ExtendedData11_Pitta_recruitment_estimability_and_model_QA_v01_preview.png", dpi=180, facecolor="white")
    plt.close(fig)
    return stem


def fine_reference_panel(ax: plt.Axes, reference: pd.DataFrame) -> None:
    metrics = ["global_fragment_recall", "LOCO_fragment_precision", "LOCO_fragment_recall"]
    labels = ["Global\nrecall", "LOCO\nprecision", "LOCO\nrecall"]
    values = reference[metrics].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    masked = np.ma.masked_invalid(values)
    cmap = mpl.colormaps["YlGnBu"].copy()
    cmap.set_bad("#ECEFF1")
    image = ax.imshow(masked, aspect="auto", vmin=0, vmax=1, cmap=cmap)
    for row in range(values.shape[0]):
        for col in range(values.shape[1]):
            value = values[row, col]
            if np.isnan(value):
                text = "NT"
                color = MUTED
            else:
                text = f"{value:.2f}"
                color = "white" if value > 0.58 else INK
            ax.text(col, row, text, ha="center", va="center", fontsize=5.2, color=color)
        ax.text(3.18, row, f"{int(reference.iloc[row]['deployed_marker_count']):,}", fontsize=5.1, color=MUTED, va="center")
    ax.set_xticks(range(3), labels)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(reference)), reference["display_label"], fontsize=5.8)
    ax.set_xlim(-0.5, 3.72)
    ax.set_title("Fine-state reference performance", loc="left", color=INK, pad=36)
    panel_tag(ax, "a", x=-0.06, y=1.19)
    ax.text(3.18, -0.95, "markers", fontsize=5.2, color=MUTED, va="center")
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_color(AXIS)
        spine.set_linewidth(0.6)
    image.set_rasterized(False)


def fine_depth_panel(ax: plt.Axes, depth: pd.DataFrame) -> None:
    plot = depth.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    height = 0.20
    ax.barh(y + height, plot["metaG_pass"], height=height, color=BLUE, label="metaG")
    ax.barh(y, plot["metaT_pass"], height=height, color=AMBER, label="metaT")
    ax.barh(y - height, plot["paired_pass"], height=height, color="#086B63", label="paired")
    for idx, row in plot.iterrows():
        for value, offset in [(row["metaG_pass"], height), (row["metaT_pass"], 0), (row["paired_pass"], -height)]:
            if int(value) > 0:
                ax.text(float(value) + 0.25, idx + offset, str(int(value)), fontsize=4.8, color=INK, va="center")
    ax.set_yticks(y, plot["display_label"], fontsize=5.7)
    ax.set_xlim(0, 26.5)
    ax.set_xlabel("Samples or paired animal-weeks passing depth gate (of 24)")
    ax.set_title("Pitta fine-state depth gates", loc="left", color=INK, pad=7)
    panel_tag(ax, "b", x=-0.16)
    clean_axis(ax, "x")
    ax.legend(frameon=False, fontsize=5.3, loc="lower right")


def fine_detectability_panel(ax: plt.Axes, matrix: pd.DataFrame) -> None:
    row_order = matrix[["marker_class", "display_label"]].drop_duplicates().reset_index(drop=True)
    column_order = (
        matrix[["animal_id", "timepoint_week", "treatment"]]
        .drop_duplicates()
        .assign(treatment_binary=lambda x: x["treatment"].eq("3-NOP").astype(int))
        .sort_values(["treatment_binary", "animal_id", "timepoint_week"])
        .reset_index(drop=True)
    )
    lookup = matrix.set_index(["marker_class", "animal_id", "timepoint_week"])["paired_state_code"]
    values = np.zeros((len(row_order), len(column_order)), dtype=int)
    for i, row in row_order.iterrows():
        for j, col in column_order.iterrows():
            values[i, j] = int(lookup.loc[(row["marker_class"], col["animal_id"], col["timepoint_week"])])
    cmap = ListedColormap(["#EEF1F2", BLUE, AMBER, "#086B63"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    ax.imshow(values, aspect="auto", interpolation="nearest", cmap=cmap, norm=norm)
    ax.set_yticks(np.arange(len(row_order)), row_order["display_label"], fontsize=5.5)
    xlabels = [f"{row.animal_id}\nW{int(row.timepoint_week)}" for row in column_order.itertuples(index=False)]
    ax.set_xticks(np.arange(len(column_order)), xlabels, rotation=90, fontsize=4.3)
    ax.axvline(11.5, color="white", lw=1.2)
    ax.plot([0.0, 0.49], [1.015, 1.015], transform=ax.transAxes, color=CONTROL, lw=3.0, clip_on=False, solid_capstyle="butt")
    ax.plot([0.51, 1.0], [1.015, 1.015], transform=ax.transAxes, color=TREATED, lw=3.0, clip_on=False, solid_capstyle="butt")
    ax.text(0.245, 1.035, "Control", transform=ax.transAxes, fontsize=5.0, color=CONTROL, ha="center", va="bottom")
    ax.text(0.755, 1.035, "3-NOP", transform=ax.transAxes, fontsize=5.0, color=TREATED, ha="center", va="bottom")
    ax.set_title("Animal-week detectability matrix", loc="left", color=INK, pad=31)
    panel_tag(ax, "c", x=-0.12, y=1.15)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_color(AXIS)
        spine.set_linewidth(0.6)
    handles = [
        Rectangle((0, 0), 1, 1, fc="#EEF1F2", ec="#D8DFE2", label="neither"),
        Rectangle((0, 0), 1, 1, fc=BLUE, ec="none", label="metaG only"),
        Rectangle((0, 0), 1, 1, fc=AMBER, ec="none", label="metaT only"),
        Rectangle((0, 0), 1, 1, fc="#086B63", ec="none", label="both"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=5.0, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.19), borderaxespad=0)


def fine_resolution_panel(ax: plt.Axes, decisions: pd.DataFrame) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    panel_tag(ax, "d", x=-0.035, y=0.98)
    ax.text(0.04, 0.97, "Resolution ledger for in vivo inference", fontsize=8.7, fontweight="bold", color=INK, va="top")
    six = decisions.loc[decisions["panel"].eq("REP_MCRABG_HAPLOTYPE")]
    modelled = int(decisions["model_decision"].astype(str).str.startswith("MODELLED").sum())
    rows = [
        (0.75, PASS, "Broad MCRI/MCRII", "Reference PASS; 24 all-sample pairs", "Sensitivity model"),
        (0.54, FAIL, "Strict broad endpoint", "5 pairs / 3 animals", "Not estimable"),
        (0.33, FAIL, "Six receptor-linked states", f"0/{len(six)} inferential references", "No treatment model"),
        (0.12, FAIL, "C452A allele", "Not LOCO-testable; 0 paired cells", "Detection audit only"),
    ]
    for y, color, title, evidence, decision in rows:
        ax.plot([0.055, 0.055], [y - 0.073, y + 0.073], color=color, lw=5.0, solid_capstyle="butt")
        ax.text(0.10, y + 0.034, title, fontsize=6.2, fontweight="bold", color=INK, va="center")
        ax.text(0.10, y - 0.026, evidence, fontsize=5.2, color=MUTED, va="center")
        ax.text(0.96, y, decision, fontsize=5.6, color=color, ha="right", va="center", fontweight="bold")


def render_extended_data_12(project: Path, data: dict[str, pd.DataFrame]) -> Path:
    fig = plt.figure(figsize=(7.35, 8.45), facecolor="white")
    fig.text(0.065, 0.985, "Fine MCR-state markers do not support six-receptor treatment inference in Pitta", fontsize=10.5, fontweight="bold", color=INK, va="top")
    grid = fig.add_gridspec(3, 2, left=0.115, right=0.982, bottom=0.075, top=0.875, height_ratios=[1.23, 1.28, 0.83], hspace=0.67, wspace=0.50)
    ax_a = fig.add_subplot(grid[0, :])
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[1, 1])
    ax_d = fig.add_subplot(grid[2, :])
    fine_reference_panel(ax_a, data["fine_reference"])
    fine_depth_panel(ax_b, data["fine_depth"])
    fine_detectability_panel(ax_c, data["fine_matrix"])
    fine_resolution_panel(ax_d, data["fine_decisions"])
    fig.text(
        0.115,
        0.012,
        "LOCO, leave-one-cluster-out; NT, not testable because an independent ANI99 cluster was unavailable. The inferential precision gate was 0.98.\n"
        "REP04 is represented by the corrected dual-genome MCRII/HAP0127 state. All fine-state treatment models were withheld before treatment labels were tested.\n"
        "Adequate depth in selected MCRI-linked markers cannot rescue failed reference generalization.",
        fontsize=4.8,
        color=MUTED,
        ha="left",
        va="bottom",
        linespacing=1.22,
    )
    stem = project / "outputs/ExtendedData12_Pitta_fine_MCR_state_identifiability_v01"
    save_figure(fig, stem)
    save_panel_crops(fig, {"a": [ax_a], "b": [ax_b], "c": [ax_c], "d": [ax_d]}, project / "outputs/extended_panels/ExtendedData12", "ExtendedData12")
    fig.savefig(project / "outputs/ExtendedData12_Pitta_fine_MCR_state_identifiability_v01_preview.png", dpi=180, facecolor="white")
    plt.close(fig)
    return stem


def run_qa(project: Path, data: dict[str, pd.DataFrame], stems: list[Path], source_paths: dict[str, Path]) -> Path:
    rows: list[dict[str, object]] = []

    def add(check: str, observed: object, expected: object, passed: bool) -> None:
        rows.append({"check": check, "observed": observed, "expected": expected, "status": "PASS" if passed else "FAIL"})

    for stem in stems:
        for suffix in ["pdf", "svg", "png", "tiff"]:
            path = stem.with_suffix(f".{suffix}")
            add(f"{stem.name}_{suffix}_exists", path.exists(), True, path.exists())
            if path.exists():
                add(f"{stem.name}_{suffix}_nonempty", path.stat().st_size, ">1000 bytes", path.stat().st_size > 1000)
        png = stem.with_suffix(".png")
        if png.exists():
            with Image.open(png) as image:
                width, height = image.size
                add(f"{stem.name}_png_width", width, ">=4000", width >= 4000)
                add(f"{stem.name}_png_height", height, ">=4500", height >= 4500)
                add(f"{stem.name}_png_mode", image.mode, "RGB or RGBA", image.mode in {"RGB", "RGBA"})

    paired = data["paired"]
    treatment_animals = paired.groupby("treatment")["animal_id"].nunique().to_dict()
    add("paired_rows", len(paired), 24, len(paired) == 24)
    add("unique_animals", paired["animal_id"].nunique(), 8, paired["animal_id"].nunique() == 8)
    add("control_animals", treatment_animals.get("Control", 0), 4, treatment_animals.get("Control", 0) == 4)
    add("treated_animals", treatment_animals.get("3-NOP", 0), 4, treatment_animals.get("3-NOP", 0) == 4)
    add("weeks", ",".join(map(str, sorted(paired["timepoint_week"].unique()))), "4,8,12", sorted(paired["timepoint_week"].unique()) == WEEKS)

    estimability = data["estimability"].set_index("endpoint")
    strict = estimability.loc["P1_RNA_DNA_MCRII_MCRI_double_log2_ratio"]
    add("strict_primary_status", strict["status"], "NOT_ESTIMABLE", strict["status"] == "NOT_ESTIMABLE")
    add("strict_primary_rows", int(strict["n_rows"]), 5, int(strict["n_rows"]) == 5)
    add("strict_primary_animals", int(strict["n_animals"]), 3, int(strict["n_animals"]) == 3)

    permutations = data["permutations"].set_index("endpoint")
    for endpoint, expected in [
        ("S4_all_samples_RNA_DNA_double_log2_ratio", 2 / 70),
        ("S5_all_samples_metaG_log2_MCRII_MCRI", 12 / 70),
        ("S6_all_samples_metaT_log2_MCRII_MCRI", 2 / 70),
    ]:
        value = float(permutations.loc[endpoint, "overall_exact_p"])
        add(f"exact_p_{endpoint}", f"{value:.12f}", f"{expected:.12f}", abs(value - expected) < 1e-12)
    add("animal_label_allocations", sorted(data["permutations"]["number_of_animal_label_permutations"].unique()).__str__(), "[70]", set(data["permutations"]["number_of_animal_label_permutations"]) == {70})

    fine_decisions = data["fine_decisions"]
    fine_modelled = int(fine_decisions["model_decision"].astype(str).str.startswith("MODELLED").sum())
    six = fine_decisions.loc[fine_decisions["panel"].eq("REP_MCRABG_HAPLOTYPE")]
    six_inferential = int(six["reference_status"].astype(str).str.startswith("PASS_INFERENTIAL").sum())
    add("fine_state_models", fine_modelled, 0, fine_modelled == 0)
    add("six_receptor_state_rows", len(six), 6, len(six) == 6)
    add("six_receptor_inferential_references", six_inferential, 0, six_inferential == 0)

    main_panel_count = len(list((project / "outputs/panels").glob("Figure9_panel_*_v01.png")))
    ed11_panel_count = len(list((project / "outputs/extended_panels/ExtendedData11").glob("ExtendedData11_panel_*_v01.png")))
    ed12_panel_count = len(list((project / "outputs/extended_panels/ExtendedData12").glob("ExtendedData12_panel_*_v01.png")))
    add("Figure9_single_panels", main_panel_count, 6, main_panel_count == 6)
    add("ExtendedData11_single_panels", ed11_panel_count, 8, ed11_panel_count == 8)
    add("ExtendedData12_single_panels", ed12_panel_count, 4, ed12_panel_count == 4)
    add("source_data_files", len(source_paths), ">=17", len(source_paths) >= 17)

    qa = pd.DataFrame(rows)
    qa_path = project / "QA/Figure9_Pitta_publication_package_QA_v01.tsv"
    qa_path.parent.mkdir(parents=True, exist_ok=True)
    qa.to_csv(qa_path, sep="\t", index=False)
    if (qa["status"] == "FAIL").any():
        failures = qa.loc[qa["status"].eq("FAIL"), "check"].tolist()
        raise SystemExit(f"QA failures: {failures}")
    return qa_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Render Figure 9 and Pitta Extended Data figures.")
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    configure_style()
    data = load_inputs(project)
    source_paths = export_source_data(project, data)
    main_stem, _ = render_main_figure(project, data)
    extended_11 = render_extended_data_11(project, data)
    extended_12 = render_extended_data_12(project, data)
    qa_path = run_qa(project, data, [main_stem, extended_11, extended_12], source_paths)
    print(f"Figure 9: {main_stem}")
    print(f"Extended Data 11: {extended_11}")
    print(f"Extended Data 12: {extended_12}")
    print(f"QA: {qa_path}")


if __name__ == "__main__":
    main()
