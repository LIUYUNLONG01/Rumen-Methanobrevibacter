#!/usr/bin/env python3
from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
SOURCE = (
    ROOT
    / "08_in_vivo_3NOP_validation/source_data/Figure6_REP04_corrected_v03"
)
RENDERS = (
    ROOT
    / "07_publication_release_v01/00_working/Figure6_v03/rendered_states"
)
MAIN_OUT = ROOT / "07_publication_release_v01/01_main_figures"
MAIN_PANELS = MAIN_OUT / "single_panels/Figure06_v03_REP04_corrected"
SUPP_OUT = (
    ROOT
    / "08_in_vivo_3NOP_validation/figures/supplementary_v03"
    / "SupplementaryFigureS3_REP04_channel_v01"
)
QA_OUT = (
    ROOT
    / "08_in_vivo_3NOP_validation/results/REP04_structure_correction_v01"
    / "static_channel_v01/QA"
)

ORDER = ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]
DISPLAY = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}
SHORT = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-bg MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}
PLOT_LABEL = dict(SHORT, REP04="HAP0127")
HEATMAP_LABEL = dict(SHORT, REP04="HAP0127 MCRII")

INK = "#223036"
MUTED = "#65747A"
GRID = "#E4E9EB"
GREEN = "#21835E"
BLUE = "#355F9A"
TEAL = "#159AA3"
ORANGE = "#E8871B"
MAGENTA = "#C2185B"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    metrics = pd.read_csv(
        SOURCE / "Figure6c_access_geometry_robustness_summary_v03.tsv",
        sep="\t",
    ).set_index("representative_id")
    connectivity = pd.read_csv(
        SOURCE / "Figure6c_connectivity_robustness_matrix_v03.tsv",
        sep="\t",
    )
    heatmap = pd.read_csv(
        SOURCE / "Figure6d_gate_heatmap_matrix_v03.tsv",
        sep="\t",
    ).set_index("representative_id")
    return metrics, connectivity, heatmap


def load_renders() -> dict[str, Image.Image]:
    return {
        receptor: Image.open(
            RENDERS / f"{receptor}_real_pocket_channel_v01.png"
        ).convert("RGB")
        for receptor in ORDER
    }


def bottleneck_text(row: pd.Series) -> str:
    if row.name == "REP01":
        return "<0.40 Å"
    value = float(row["consensus_bottleneck_median_A"])
    if np.isclose(value, 1.375):
        return "1.375 Å"
    if np.isclose(value, 0.825):
        return "0.825 Å"
    return f"{value:.2f} Å"


def title_text(receptor: str, compact: bool = False) -> str:
    if receptor == "REP04" and not compact:
        return "REP04 | HAP0127 dual-background\nMCRII"
    return f"{receptor} | {SHORT[receptor]}"


def draw_structure_axis(
    ax: plt.Axes,
    receptor: str,
    metrics: pd.DataFrame,
    renders: dict[str, Image.Image],
    *,
    title_size: float,
    annotate_corrected_gate: bool = False,
) -> None:
    row = metrics.loc[receptor]
    open_at_one = int(row["conditions_open_at_probe1_0A"]) == 4
    state_color = GREEN if open_at_one else BLUE
    ax.imshow(renders[receptor])
    ax.set_title(
        title_text(receptor),
        loc="left",
        fontsize=title_size,
        fontweight="bold",
        color=INK,
        pad=2,
    )
    ax.text(
        0.01,
        0.985,
        f"bottleneck {bottleneck_text(row)} | "
        f"1.0 Å path {int(row['conditions_open_at_probe1_0A'])}/4",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=max(5.6, title_size - 1.4),
        fontweight="bold",
        color=state_color,
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.78, "pad": 1.2},
    )
    if receptor == "REP04" and annotate_corrected_gate:
        ax.text(
            0.01,
            0.02,
            "Corrected McrG gate labels: F120 Leu; F123 Arg",
            transform=ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=max(5.5, title_size - 1.6),
            fontweight="bold",
            color=TEAL,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.2},
        )
    ax.set_axis_off()


def draw_bottleneck_axis(ax: plt.Axes, metrics: pd.DataFrame) -> None:
    state_order = ["REP04", "REP02", "REP03", "REP05", "REP06", "REP01"]
    y = np.arange(len(state_order))
    for yi, receptor in zip(y, state_order, strict=True):
        row = metrics.loc[receptor]
        if receptor == "REP01":
            ax.scatter(0.40, yi, s=34, color=BLUE, edgecolor="white", linewidth=0.7, zorder=3)
            ax.annotate(
                "<0.40",
                xy=(0.40, yi),
                xytext=(0.53, yi),
                fontsize=7,
                ha="left",
                va="center",
                color=BLUE,
                arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 0.9},
            )
            continue
        value = float(row["consensus_bottleneck_median_A"])
        low = float(row["consensus_bottleneck_min_A"])
        high = float(row["consensus_bottleneck_max_A"])
        color = ORANGE if receptor == "REP04" else GREEN
        ax.errorbar(
            value,
            yi,
            xerr=[[value - low], [high - value]],
            fmt="o",
            ms=5,
            mfc=color,
            mec="white",
            mew=0.6,
            ecolor="#56656C",
            elinewidth=1.0,
            capsize=3,
            zorder=3,
        )
    ax.axvline(1.0, color="#899499", lw=0.8, ls="--")
    ax.text(
        1.012,
        0.98,
        "1.0 Å probe",
        transform=ax.get_xaxis_transform(),
        fontsize=6.3,
        color=MUTED,
        rotation=90,
        va="top",
    )
    ax.set_yticks(y, [PLOT_LABEL[receptor] for receptor in state_order])
    ax.invert_yaxis()
    ax.set_xlim(0.25, 1.49)
    ax.set_xlabel("Consensus maximum connected probe radius (Å)")
    ax.set_title("Access bottleneck", loc="left", pad=7)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#7D888D")
    ax.tick_params(labelsize=6.8, colors="#4D585D")
    ax.grid(axis="x", color=GRID, lw=0.65, zorder=0)


def connectivity_matrix(connectivity: pd.DataFrame) -> tuple[list[str], np.ndarray]:
    state_order = ["REP04", "REP02", "REP03", "REP05", "REP06", "REP01"]
    probes = [0.8, 1.0, 1.2, 1.4]
    matrix = np.zeros((len(state_order), len(probes)), dtype=int)
    for i, receptor in enumerate(state_order):
        for j, probe in enumerate(probes):
            row = connectivity[
                connectivity["representative_id"].eq(receptor)
                & np.isclose(connectivity["probe_radius_A"], probe)
            ]
            if len(row) != 1:
                raise RuntimeError(f"Connectivity cell is not unique: {receptor}, {probe}")
            matrix[i, j] = int(row.iloc[0]["open_condition_count"])
    return state_order, matrix


def draw_connectivity_axis(ax: plt.Axes, connectivity: pd.DataFrame) -> None:
    state_order, matrix = connectivity_matrix(connectivity)
    cmap = LinearSegmentedColormap.from_list(
        "open_conditions", ["#F3F5F5", "#A7D5C7", GREEN]
    )
    image = ax.imshow(matrix, cmap=cmap, vmin=0, vmax=4, aspect="auto")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            ax.text(
                j,
                i,
                f"{value}/4",
                ha="center",
                va="center",
                fontsize=6.4,
                fontweight="bold",
                color="white" if value >= 3 else INK,
            )
    ax.set_xticks(range(4), [0.8, 1.0, 1.2, 1.4])
    ax.set_yticks(range(6), [PLOT_LABEL[receptor] for receptor in state_order])
    ax.set_xlabel("Probe radius (Å)")
    ax.set_title("Connectivity robustness", loc="left", pad=7)
    ax.tick_params(length=0, labelsize=6.6)
    ax.spines[:].set_visible(False)
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=0.035, pad=0.025, ticks=range(5))
    colorbar.set_label("Count", fontsize=6.5, labelpad=3)
    colorbar.ax.tick_params(labelsize=6)


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.12, y: float = 1.04) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        ha="left",
        va="bottom",
        color="black",
        clip_on=False,
    )


def save_figure(fig: plt.Figure, stem: Path, dpi: int = 600) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(stem.with_suffix(".png"), dpi=dpi, facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), dpi=dpi, facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), dpi=dpi, facecolor="white")


def assemble_main(
    metrics: pd.DataFrame,
    connectivity: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> Path:
    fig = plt.figure(figsize=(7.2, 6.8), facecolor="white")
    outer = fig.add_gridspec(
        2,
        2,
        height_ratios=[1.88, 1.0],
        width_ratios=[1.0, 1.06],
        left=0.10,
        right=0.962,
        top=0.94,
        bottom=0.13,
        hspace=0.32,
        wspace=0.40,
    )
    top = outer[0, :].subgridspec(2, 3, hspace=0.20, wspace=0.08)
    axes: list[plt.Axes] = []
    for index, receptor in enumerate(ORDER):
        ax = fig.add_subplot(top[index // 3, index % 3])
        draw_structure_axis(
            ax,
            receptor,
            metrics,
            renders,
            title_size=7.0 if receptor == "REP04" else 7.4,
        )
        axes.append(ax)
    panel_tag(axes[0], "a", x=-0.13, y=1.10)
    axes[0].text(
        0.0,
        1.10,
        "Six MCR receptor states occupy distinct pocket-channel configurations",
        transform=axes[0].transAxes,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
        clip_on=False,
    )

    ax_b = fig.add_subplot(outer[1, 0])
    draw_bottleneck_axis(ax_b, metrics)
    panel_tag(ax_b, "b", x=-0.19)
    ax_c = fig.add_subplot(outer[1, 1])
    draw_connectivity_axis(ax_c, connectivity)
    panel_tag(ax_c, "c", x=-0.18)
    fig.text(
        0.10,
        0.035,
        "Static connected-probe analysis. REP01 is left-censored (<0.40 Å). "
        "Corrected REP04 exactly reproduced the frozen 1.375-Å result and 4/4 "
        "connectivity at a 1.0-Å probe. Values do not represent ligand-entry "
        "kinetics or dynamic opening probabilities.",
        ha="left",
        va="bottom",
        fontsize=6.3,
        color=MUTED,
        wrap=True,
    )
    stem = MAIN_OUT / "Figure6_MCR_pocket_channel_states_v03_REP04_corrected"
    save_figure(fig, stem)
    plt.close(fig)
    return stem


def save_main_panels(
    metrics: pd.DataFrame,
    connectivity: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> None:
    MAIN_PANELS.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(7.2, 4.45), facecolor="white")
    grid = fig.add_gridspec(2, 3, left=0.025, right=0.985, top=0.92, bottom=0.04, hspace=0.22, wspace=0.07)
    for index, receptor in enumerate(ORDER):
        ax = fig.add_subplot(grid[index // 3, index % 3])
        draw_structure_axis(ax, receptor, metrics, renders, title_size=7.6)
    fig.suptitle(
        "Six MCR receptor states occupy distinct pocket-channel configurations",
        fontsize=10,
        fontweight="bold",
        y=0.985,
    )
    fig.savefig(MAIN_PANELS / "Figure06_panel_a_v03_REP04_corrected.png", dpi=600, facecolor="white")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(3.6, 3.0), facecolor="white")
    fig.subplots_adjust(left=0.36, right=0.96, top=0.88, bottom=0.17)
    draw_bottleneck_axis(ax, metrics)
    fig.savefig(MAIN_PANELS / "Figure06_panel_b_v03_REP04_corrected.png", dpi=600, facecolor="white")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(3.9, 3.0), facecolor="white")
    fig.subplots_adjust(left=0.32, right=0.90, top=0.88, bottom=0.17)
    draw_connectivity_axis(ax, connectivity)
    fig.savefig(MAIN_PANELS / "Figure06_panel_c_v03_REP04_corrected.png", dpi=600, facecolor="white")
    plt.close(fig)


def pretty_gate_label(value: str) -> str:
    role, residue, amino_acid = value.split(":")
    greek = {"alpha": "α", "beta": "β", "gamma": "γ"}[role]
    return f"{greek}{int(residue)} {amino_acid}"


def draw_gate_heatmap(ax: plt.Axes, heatmap: pd.DataFrame) -> None:
    state_order = ["REP04", "REP02", "REP03", "REP05", "REP06", "REP01"]
    matrix = heatmap.loc[state_order].to_numpy(dtype=float)
    masked = np.ma.masked_invalid(matrix)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("white")
    image = ax.imshow(masked, aspect="auto", cmap=cmap, vmin=0, vmax=0.17)
    ax.set_yticks(range(len(state_order)), [HEATMAP_LABEL[receptor] for receptor in state_order])
    ax.set_xticks(
        range(heatmap.shape[1]),
        [pretty_gate_label(column) for column in heatmap.columns],
        rotation=58,
        ha="right",
        rotation_mode="anchor",
    )
    ax.tick_params(labelsize=5.6, length=2)
    ax.set_xlabel("REP01-referenced homologous gate position", fontsize=7)
    ax.set_title(
        "Homologous gate-contact architecture differs across receptor states",
        loc="left",
        fontsize=9,
        fontweight="bold",
        pad=7,
    )
    colorbar = ax.figure.colorbar(image, ax=ax, fraction=0.025, pad=0.018)
    colorbar.set_label("Within-state gate contact fraction", fontsize=6.5)
    colorbar.ax.tick_params(labelsize=5.8)


def assemble_supplementary(
    metrics: pd.DataFrame,
    heatmap: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> Path:
    SUPP_OUT.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(7.2, 8.15), facecolor="white")
    top = fig.add_gridspec(
        2,
        3,
        left=0.055,
        right=0.98,
        top=0.925,
        bottom=0.48,
        hspace=0.20,
        wspace=0.08,
    )
    for index, receptor in enumerate(ORDER):
        ax = fig.add_subplot(top[index // 3, index % 3])
        draw_structure_axis(
            ax,
            receptor,
            metrics,
            renders,
            title_size=7.5,
            annotate_corrected_gate=True,
        )
        panel_tag(ax, chr(ord("a") + index), x=-0.10, y=1.02)

    legend = [
        Line2D([0], [0], lw=5, color="#D7DBDD", label="protein pocket shell"),
        Line2D([0], [0], lw=5, color="#65C6D5", label="1.0 A target envelope"),
        Line2D([0], [0], lw=5, color=ORANGE, label="measured bottleneck core"),
        Line2D([0], [0], lw=5, color=MAGENTA, label="shared homologous gate"),
        Line2D([0], [0], lw=5, color=TEAL, label="state-enriched contact residues"),
    ]
    fig.legend(
        handles=legend,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.475),
        ncol=3,
        frameon=False,
        fontsize=6,
        handlelength=1.2,
        columnspacing=1.0,
    )

    ax_g = fig.add_axes([0.13, 0.17, 0.80, 0.235])
    draw_gate_heatmap(ax_g, heatmap)
    panel_tag(ax_g, "g", x=-0.14, y=1.05)
    fig.suptitle(
        "Corrected REP04 preserves the six-state static channel architecture",
        x=0.055,
        y=0.975,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.018,
        "The corrected REP04 channel masks and gate-contact geometry are identical "
        "to the frozen calculation; McrG gate residues are renumbered from F307/F310 "
        "to F120/F123. REP01 contact fractions are undefined because no connected path "
        "was detected at tested probe radii. Static accessibility is not ligand-entry kinetics.",
        ha="left",
        va="bottom",
        fontsize=6.1,
        color=MUTED,
        wrap=True,
    )
    stem = SUPP_OUT / "SupplementaryFigureS3_REP04_corrected_channel_v01"
    save_figure(fig, stem)
    plt.close(fig)

    for index, receptor in enumerate(ORDER):
        fig, ax = plt.subplots(figsize=(3.2, 3.2), facecolor="white")
        fig.subplots_adjust(left=0.02, right=0.98, top=0.90, bottom=0.02)
        draw_structure_axis(
            ax,
            receptor,
            metrics,
            renders,
            title_size=8.5,
            annotate_corrected_gate=True,
        )
        fig.savefig(
            SUPP_OUT / f"FigureS3_panel_{chr(ord('a') + index)}_v01.png",
            dpi=600,
            facecolor="white",
        )
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.0, 3.0), facecolor="white")
    fig.subplots_adjust(left=0.18, right=0.93, top=0.88, bottom=0.32)
    draw_gate_heatmap(ax, heatmap)
    fig.savefig(SUPP_OUT / "FigureS3_panel_g_v01.png", dpi=600, facecolor="white")
    plt.close(fig)
    return stem


def run_qa(main_stem: Path, supplementary_stem: Path) -> None:
    checks: list[dict[str, object]] = []

    def add(check: str, observed: object, expected: object, passed: bool) -> None:
        checks.append(
            {
                "check": check,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if passed else "FAIL",
            }
        )

    for label, stem in (("main", main_stem), ("supplementary", supplementary_stem)):
        for suffix in (".png", ".pdf", ".svg"):
            path = stem.with_suffix(suffix)
            add(
                f"{label}_{suffix[1:]}_exists",
                path.is_file(),
                True,
                path.is_file() and path.stat().st_size > 1000,
            )
        with Image.open(stem.with_suffix(".png")) as image:
            pixels = np.asarray(image.convert("RGB").resize((240, 240)), dtype=float)
            add(
                f"{label}_png_nonblank",
                round(float(pixels.std()), 3),
                ">10",
                float(pixels.std()) > 10,
            )
            add(
                f"{label}_png_dimensions",
                f"{image.width}x{image.height}",
                ">=3000 px long edge",
                max(image.size) >= 3000,
            )

    source_text = "\n".join(
        path.read_text(errors="ignore")
        for path in SOURCE.glob("*.tsv")
    )
    add(
        "corrected_sources_exclude_legacy_fusion_label",
        "mcrDG-fusion" in source_text,
        False,
        "mcrDG-fusion" not in source_text,
    )
    add(
        "main_single_panel_count",
        len(list(MAIN_PANELS.glob("*.png"))),
        3,
        len(list(MAIN_PANELS.glob("*.png"))) == 3,
    )
    add(
        "supplementary_single_panel_count",
        len(list(SUPP_OUT.glob("FigureS3_panel_*.png"))),
        7,
        len(list(SUPP_OUT.glob("FigureS3_panel_*.png"))) == 7,
    )
    qa = pd.DataFrame(checks)
    qa.to_csv(
        QA_OUT / "Figure6_v03_REP04_corrected_render_QA_v01.tsv",
        sep="\t",
        index=False,
    )
    if qa["status"].eq("FAIL").any():
        failed = qa.loc[qa["status"].eq("FAIL"), "check"].tolist()
        raise RuntimeError(f"Figure 6 render QA failed: {failed}")

    assets = []
    for root in (MAIN_PANELS, SUPP_OUT):
        for path in sorted(root.glob("*")):
            if path.is_file():
                assets.append(
                    {
                        "file": str(path.relative_to(ROOT)),
                        "bytes": path.stat().st_size,
                        "sha256": sha256(path),
                    }
                )
    for suffix in (".png", ".pdf", ".svg"):
        path = main_stem.with_suffix(suffix)
        assets.append(
            {
                "file": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    pd.DataFrame(assets).to_csv(
        QA_OUT / "Figure6_v03_REP04_corrected_SHA256_v01.tsv",
        sep="\t",
        index=False,
    )


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.titleweight": "bold",
            "axes.labelsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    MAIN_OUT.mkdir(parents=True, exist_ok=True)
    QA_OUT.mkdir(parents=True, exist_ok=True)
    metrics, connectivity, heatmap = load_data()
    if "mcrDG-fusion" in " ".join(metrics["display_label"].astype(str)):
        raise RuntimeError("Legacy REP04 fusion label remains in corrected metrics")
    renders = load_renders()
    main_stem = assemble_main(metrics, connectivity, renders)
    save_main_panels(metrics, connectivity, renders)
    supplementary_stem = assemble_supplementary(metrics, heatmap, renders)
    run_qa(main_stem, supplementary_stem)
    print(f"Corrected Figure 6 assembled: {main_stem}")
    print(f"Corrected Figure S3 assembled: {supplementary_stem}")


if __name__ == "__main__":
    main()
