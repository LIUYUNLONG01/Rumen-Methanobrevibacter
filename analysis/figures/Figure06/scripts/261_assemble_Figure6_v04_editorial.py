#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image


BUNDLE = Path(__file__).resolve().parents[1]
INPUTS = BUNDLE / "inputs"
SOURCE = INPUTS / "corrected_source_tables"
RENDERS = INPUTS / "structure_renders_frozen"
OUTPUTS = BUNDLE / "outputs"
PANELS = OUTPUTS / "panels_v04_editorial"
SOURCE_DATA = BUNDLE / "source_data"
QA = BUNDLE / "QA"

MAIN_STEM = OUTPUTS / "Figure6_MCR_pocket_channel_states_v04_editorial"

ORDER = ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]
PLOT_ORDER = ["REP04", "REP02", "REP03", "REP05", "REP06", "REP01"]
EXPECTED_LABELS = {
    "REP01": "paired MCRI",
    "REP02": "paired MCRII",
    "REP03": "C452A MCRII",
    "REP04": "HAP0127 dual-background MCRII",
    "REP05": "MCRI-only",
    "REP06": "MCRII-only",
}
PLOT_LABELS = dict(EXPECTED_LABELS, REP04="HAP0127 MCRII")
EXPECTED_METRICS = {
    "REP01": (0.0, 0.0, 0.0, 0),
    "REP02": (1.20, 1.15, 1.25, 4),
    "REP03": (1.15, 1.15, 1.15, 4),
    "REP04": (1.375, 1.35, 1.40, 4),
    "REP05": (1.10, 1.05, 1.15, 4),
    "REP06": (0.825, 0.80, 0.85, 0),
}
EXPECTED_CONNECTIVITY = {
    "REP01": [0, 0, 0, 0],
    "REP02": [4, 4, 2, 0],
    "REP03": [4, 4, 0, 0],
    "REP04": [4, 4, 4, 2],
    "REP05": [4, 4, 0, 0],
    "REP06": [4, 0, 0, 0],
}
PROBES = [0.8, 1.0, 1.2, 1.4]

INK = "#17242A"
MUTED = "#637177"
GRID = "#DDE4E6"
SEPARATOR = "#CDD5D8"
OPEN = "#16845B"
CLOSED = "#315E9C"
PALE_OPEN = "#DCEFE5"
PALE_CLOSED = "#E2EAF7"
CYAN = "#6FC4D0"
MAGENTA = "#C21F62"
TEAL = "#008B91"
POCKET = "#C7CACB"
GOLD = "#E28B09"
CORE_COLORS = {
    "REP01": "#3B4D9E",
    "REP02": "#61B276",
    "REP03": "#7AC06B",
    "REP04": "#F2911F",
    "REP05": "#28A2A5",
    "REP06": "#336BBF",
}


def configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.5,
            "axes.titlesize": 9.2,
            "axes.titleweight": "bold",
            "axes.labelsize": 7.8,
            "axes.linewidth": 0.65,
            "xtick.labelsize": 6.8,
            "ytick.labelsize": 6.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Image.Image]]:
    labels = pd.read_csv(SOURCE / "Figure6_receptor_display_labels_v03.tsv", sep="\t")
    observed_labels = dict(zip(labels["representative_id"], labels["display_label"], strict=True))
    if observed_labels != EXPECTED_LABELS:
        raise RuntimeError(f"Corrected display labels changed: {observed_labels}")

    metrics = pd.read_csv(
        SOURCE / "Figure6c_access_geometry_robustness_summary_v03.tsv", sep="\t"
    ).set_index("representative_id")
    connectivity = pd.read_csv(
        SOURCE / "Figure6c_connectivity_robustness_matrix_v03.tsv", sep="\t"
    )
    renders = {
        representative: Image.open(
            RENDERS / f"{representative}_real_pocket_channel_v01.png"
        ).convert("RGB")
        for representative in ORDER
    }
    return metrics, connectivity, renders


def bottleneck_display(representative: str, value: float) -> str:
    if representative == "REP01":
        return "<0.40 Å"
    if np.isclose(value, 1.375):
        return "1.375 Å"
    if np.isclose(value, 0.825):
        return "0.825 Å"
    return f"{value:.2f} Å"


def is_open(row: pd.Series) -> bool:
    return int(row["conditions_open_at_probe1_0A"]) == 4


def active_site_locator(image: Image.Image) -> tuple[float, float, str, int]:
    pixels = np.asarray(image, dtype=np.float32)
    height, width = pixels.shape[:2]
    red, green, blue = pixels[..., 0], pixels[..., 1], pixels[..., 2]
    yy, xx = np.indices((height, width))
    central = (
        (xx > 0.25 * width)
        & (xx < 0.75 * width)
        & (yy > 0.22 * height)
        & (yy < 0.76 * height)
    )
    gold_like = (
        (red > 105)
        & (green > 35)
        & (green < 180)
        & (blue < 105)
        & (red > 1.20 * green)
        & central
    )
    y_values, x_values = np.where(gold_like)
    if len(x_values) < 100:
        # All six structures were rendered from one frozen aligned PyMOL camera.
        return 0.48 * width, 0.50 * height, "fixed_aligned_view_fallback", int(len(x_values))
    return (
        float(np.median(x_values)),
        float(np.median(y_values)),
        "gold_pixel_median",
        int(len(x_values)),
    )


def detect_active_site_center(image: Image.Image) -> tuple[float, float]:
    center_x, center_y, _, _ = active_site_locator(image)
    return center_x, center_y


def active_site_crop(image: Image.Image) -> Image.Image:
    center_x, center_y = detect_active_site_center(image)
    half_width = 350
    left = max(0, int(round(center_x - half_width)))
    upper = max(0, int(round(center_y - half_width)))
    right = min(image.width, left + 2 * half_width)
    lower = min(image.height, upper + 2 * half_width)
    left = max(0, right - 2 * half_width)
    upper = max(0, lower - 2 * half_width)
    return image.crop((left, upper, right, lower))


def draw_circular_inset(ax: plt.Axes, image: Image.Image, status_color: str) -> None:
    crop = active_site_crop(image)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    inset_image = ax.imshow(crop, extent=(0, 1, 0, 1), interpolation="lanczos", zorder=2)
    clip_circle = Circle((0.5, 0.5), 0.485, transform=ax.transAxes)
    inset_image.set_clip_path(clip_circle)
    ax.add_patch(
        Circle(
            (0.5, 0.5),
            0.485,
            transform=ax.transAxes,
            facecolor="none",
            edgecolor="white",
            linewidth=3.0,
            zorder=3,
        )
    )
    ax.add_patch(
        Circle(
            (0.5, 0.5),
            0.485,
            transform=ax.transAxes,
            facecolor="none",
            edgecolor=status_color,
            linewidth=1.1,
            zorder=4,
        )
    )
    ax.set_aspect("equal")
    ax.set_axis_off()


def draw_state_cell(
    figure: plt.Figure,
    subplotspec,
    representative: str,
    metrics: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> tuple[plt.Axes, plt.Axes]:
    row = metrics.loc[representative]
    open_state = is_open(row)
    status_color = OPEN if open_state else CLOSED
    badge_color = PALE_OPEN if open_state else PALE_CLOSED
    status_word = "OPEN" if open_state else "CLOSED"
    condition_count = int(row["conditions_open_at_probe1_0A"])
    value = float(row["consensus_bottleneck_median_A"])

    cell = subplotspec.subgridspec(2, 1, height_ratios=[0.18, 0.82], hspace=0.01)
    title_ax = figure.add_subplot(cell[0, 0])
    image_ax = figure.add_subplot(cell[1, 0])

    title_ax.set_axis_off()
    title_ax.add_patch(
        Rectangle((0.0, 0.54), 0.17, 0.36, facecolor=badge_color, edgecolor="none")
    )
    title_ax.text(
        0.085,
        0.72,
        representative,
        ha="center",
        va="center",
        fontsize=7.2,
        fontweight="bold",
        color=INK,
    )
    title_ax.text(
        0.205,
        0.72,
        EXPECTED_LABELS[representative],
        ha="left",
        va="center",
        fontsize=6.75 if representative == "REP04" else 7.2,
        fontweight="bold",
        color=INK,
    )
    title_ax.text(
        0.0,
        0.18,
        f"bottleneck {bottleneck_display(representative, value)}  |  "
        f"{status_word} at 1.0 Å ({condition_count}/4)",
        ha="left",
        va="center",
        fontsize=6.35,
        fontweight="bold",
        color=status_color,
    )

    image = renders[representative]
    image_ax.imshow(image, interpolation="lanczos")
    image_ax.set_xlim(45, image.width - 45)
    image_ax.set_ylim(image.height - 60, 60)
    image_ax.set_axis_off()

    center_x, center_y = detect_active_site_center(image)
    image_ax.add_patch(
        Circle(
            (center_x, center_y),
            radius=265,
            fill=False,
            edgecolor="#9AA7AC",
            linewidth=0.55,
            linestyle=(0, (2.2, 2.2)),
            alpha=0.85,
        )
    )
    inset = image_ax.inset_axes([0.715, 0.48, 0.275, 0.43])
    draw_circular_inset(inset, image, status_color)
    image_ax.text(
        0.852,
        0.18,
        bottleneck_display(representative, value),
        transform=image_ax.transAxes,
        ha="center",
        va="center",
        fontsize=6.4,
        fontweight="bold",
        color=status_color,
    )
    image_ax.text(
        0.852,
        0.105,
        status_word,
        transform=image_ax.transAxes,
        ha="center",
        va="center",
        fontsize=6.15,
        fontweight="bold",
        color=status_color,
    )
    return title_ax, image_ax


def add_cell_separators(figure: plt.Figure, title_axes: list[plt.Axes], image_axes: list[plt.Axes]) -> None:
    figure.canvas.draw()
    for column in (0, 1):
        right = image_axes[column].get_position().x1
        left = image_axes[column + 1].get_position().x0
        x_value = (right + left) / 2
        y_bottom = image_axes[3].get_position().y0
        y_top = title_axes[0].get_position().y1
        figure.add_artist(
            Line2D(
                [x_value, x_value],
                [y_bottom, y_top],
                transform=figure.transFigure,
                color=SEPARATOR,
                linewidth=0.55,
            )
        )
    top_bottom = image_axes[0].get_position().y0
    bottom_top = title_axes[3].get_position().y1
    y_value = (top_bottom + bottom_top) / 2
    figure.add_artist(
        Line2D(
            [title_axes[0].get_position().x0, image_axes[2].get_position().x1],
            [y_value, y_value],
            transform=figure.transFigure,
            color=SEPARATOR,
            linewidth=0.55,
        )
    )


def draw_panel_a(
    figure: plt.Figure,
    subplotspec,
    metrics: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> None:
    grid = subplotspec.subgridspec(2, 3, hspace=0.13, wspace=0.07)
    title_axes: list[plt.Axes] = []
    image_axes: list[plt.Axes] = []
    for index, representative in enumerate(ORDER):
        title_ax, image_ax = draw_state_cell(
            figure,
            grid[index // 3, index % 3],
            representative,
            metrics,
            renders,
        )
        title_axes.append(title_ax)
        image_axes.append(image_ax)
    add_cell_separators(figure, title_axes, image_axes)


def draw_structure_legend(ax: plt.Axes) -> None:
    ax.set_axis_off()
    core_tuple = tuple(
        Patch(facecolor=CORE_COLORS[representative], edgecolor="none")
        for representative in ORDER
    )
    handles = [
        Patch(facecolor=POCKET, edgecolor="none", alpha=0.85),
        Patch(facecolor=CYAN, edgecolor="none", alpha=0.85),
        Patch(facecolor="none", edgecolor=CLOSED, linewidth=1.2),
        Patch(facecolor=MAGENTA, edgecolor="none"),
        Patch(facecolor=TEAL, edgecolor="none"),
        core_tuple,
    ]
    labels = [
        "F430-proximal pocket",
        "1.0-Å target path",
        "Local closed-path mesh",
        "Homologous gate",
        "State-enriched contacts",
        "Measured bottleneck core",
    ]
    ax.legend(
        handles,
        labels,
        loc="center",
        ncol=6,
        frameon=False,
        fontsize=5.85,
        handlelength=1.7,
        handleheight=0.9,
        columnspacing=0.9,
        handler_map={tuple: HandlerTuple(ndivide=None, pad=0.0)},
    )


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.15, y: float = 1.03) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=12,
        fontweight="bold",
        color="black",
        clip_on=False,
    )


def draw_bottleneck_axis(ax: plt.Axes, metrics: pd.DataFrame, standalone: bool = False) -> None:
    y_positions = np.arange(len(PLOT_ORDER))
    for y_position, representative in zip(y_positions, PLOT_ORDER, strict=True):
        row = metrics.loc[representative]
        status_color = OPEN if is_open(row) else CLOSED
        if representative == "REP01":
            ax.scatter(
                0.40,
                y_position,
                s=40,
                color=CLOSED,
                edgecolor="white",
                linewidth=0.7,
                zorder=4,
            )
            ax.annotate(
                "<0.40",
                xy=(0.40, y_position),
                xytext=(0.56, y_position),
                ha="left",
                va="center",
                fontsize=6.7,
                fontweight="bold",
                color=CLOSED,
                arrowprops={"arrowstyle": "-|>", "color": CLOSED, "lw": 0.9},
            )
            continue

        value = float(row["consensus_bottleneck_median_A"])
        low = float(row["consensus_bottleneck_min_A"])
        high = float(row["consensus_bottleneck_max_A"])
        ax.errorbar(
            value,
            y_position,
            xerr=[[value - low], [high - value]],
            fmt="o",
            ms=5.8 if representative == "REP04" else 5.1,
            mfc=status_color,
            mec=CORE_COLORS[representative] if representative == "REP04" else "white",
            mew=1.1 if representative == "REP04" else 0.7,
            ecolor=status_color,
            elinewidth=1.0,
            capsize=3.0,
            zorder=4,
        )
        ax.text(
            value + 0.065,
            y_position,
            bottleneck_display(representative, value).replace(" Å", ""),
            ha="left",
            va="center",
            fontsize=6.55,
            fontweight="bold" if representative == "REP04" else "normal",
            color=INK,
        )

    ax.axvline(1.0, color="#78868C", linewidth=0.85, linestyle=(0, (3, 2)), zorder=1)
    ax.text(
        1.015,
        0.965,
        "1.0-Å probe",
        transform=ax.get_xaxis_transform(),
        rotation=90,
        ha="left",
        va="top",
        fontsize=6.1,
        color=MUTED,
    )

    bracket_x = 1.51
    for start, end, color, label in [
        (-0.28, 3.28, OPEN, "OPEN\nat 1.0 Å"),
        (3.72, 5.28, CLOSED, "CLOSED\nat 1.0 Å"),
    ]:
        ax.plot([bracket_x, bracket_x], [start, end], color=color, linewidth=0.9, clip_on=False)
        ax.plot([bracket_x - 0.018, bracket_x], [start, start], color=color, linewidth=0.9, clip_on=False)
        ax.plot([bracket_x - 0.018, bracket_x], [end, end], color=color, linewidth=0.9, clip_on=False)
        ax.text(
            bracket_x + 0.025,
            (start + end) / 2,
            label,
            ha="left",
            va="center",
            fontsize=5.9,
            fontweight="bold",
            color=color,
            linespacing=0.95,
        )

    labels = [PLOT_LABELS[representative] for representative in PLOT_ORDER]
    ax.set_yticks(y_positions, labels)
    ax.invert_yaxis()
    for tick, representative in zip(ax.get_yticklabels(), PLOT_ORDER, strict=True):
        tick.set_color(OPEN if is_open(metrics.loc[representative]) else CLOSED)
        if representative == "REP04":
            tick.set_fontweight("bold")
    ax.set_xlim(0.20, 1.68)
    ax.set_xticks([0.4, 0.6, 0.8, 1.0, 1.2, 1.4])
    ax.set_xlabel("Consensus maximum connected probe radius (Å)")
    ax.set_title("Access bottleneck", loc="left", pad=7)
    ax.grid(axis="x", color=GRID, linewidth=0.65, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#7C898E")
    ax.tick_params(colors="#49565C", width=0.6)
    ax.text(
        0.0,
        -0.20 if standalone else -0.23,
        "REP01 is left-censored: no connected path was found at tested radii ≥0.40 Å.",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=5.7,
        color=MUTED,
        clip_on=False,
    )


def connectivity_matrix(connectivity: pd.DataFrame) -> np.ndarray:
    matrix = np.zeros((len(PLOT_ORDER), len(PROBES)), dtype=int)
    for row_index, representative in enumerate(PLOT_ORDER):
        for column_index, probe in enumerate(PROBES):
            selected = connectivity[
                connectivity["representative_id"].eq(representative)
                & np.isclose(connectivity["probe_radius_A"], probe)
            ]
            if len(selected) != 1:
                raise RuntimeError(f"Connectivity cell is not unique: {representative}, {probe}")
            if int(selected.iloc[0]["condition_count"]) != 4:
                raise RuntimeError(f"Unexpected condition count: {representative}, {probe}")
            matrix[row_index, column_index] = int(selected.iloc[0]["open_condition_count"])
    return matrix


def draw_connectivity_axis(
    ax: plt.Axes,
    connectivity: pd.DataFrame,
    metrics: pd.DataFrame,
) -> None:
    matrix = connectivity_matrix(connectivity)
    colors = ["#F2F4F4", "#D8EAE4", "#A8D2C4", "#64AF94", OPEN]
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(-0.5, 5.5, 1), cmap.N)
    image = ax.imshow(matrix, cmap=cmap, norm=norm, aspect="auto")

    for row_index in range(matrix.shape[0]):
        for column_index in range(matrix.shape[1]):
            value = int(matrix[row_index, column_index])
            ax.text(
                column_index,
                row_index,
                f"{value}/4",
                ha="center",
                va="center",
                fontsize=6.5,
                fontweight="bold",
                color="white" if value >= 3 else INK,
            )

    ax.add_patch(
        Rectangle(
            (0.5, -0.5),
            1.0,
            len(PLOT_ORDER),
            fill=False,
            edgecolor="#536168",
            linewidth=0.75,
        )
    )
    ax.set_xticks(range(len(PROBES)), [f"{probe:.1f} Å" for probe in PROBES])
    ax.set_yticks(range(len(PLOT_ORDER)), [PLOT_LABELS[rep] for rep in PLOT_ORDER])
    for tick, representative in zip(ax.get_yticklabels(), PLOT_ORDER, strict=True):
        tick.set_color(OPEN if is_open(metrics.loc[representative]) else CLOSED)
        if representative == "REP04":
            tick.set_fontweight("bold")
    ax.set_xlabel("Probe radius")
    ax.set_title("Connectivity robustness across probe radii", loc="left", pad=7)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-0.5, len(PROBES), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(PLOT_ORDER), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.9)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.spines[:].set_visible(False)

    colorbar_ax = ax.inset_axes([1.035, 0.05, 0.035, 0.90])
    colorbar = ax.figure.colorbar(image, cax=colorbar_ax, ticks=range(5))
    colorbar.ax.tick_params(labelsize=5.8, width=0.55, length=2.5)
    colorbar.outline.set_linewidth(0.65)
    colorbar.set_label("Connected paths (out of 4)", fontsize=5.7, labelpad=4)


def save_figure(figure: plt.Figure, stem: Path, preview: bool = False) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(stem.with_suffix(".pdf"), dpi=600, facecolor="white")
    figure.savefig(stem.with_suffix(".svg"), dpi=600, facecolor="white")
    figure.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    if preview:
        figure.savefig(stem.parent / f"{stem.name}_preview.png", dpi=200, facecolor="white")


def assemble_main(
    metrics: pd.DataFrame,
    connectivity: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> None:
    figure = plt.figure(figsize=(7.2, 6.45), facecolor="white")
    outer = figure.add_gridspec(
        4,
        1,
        height_ratios=[0.065, 0.59, 0.052, 0.293],
        left=0.045,
        right=0.955,
        top=0.985,
        bottom=0.080,
        hspace=0.055,
    )

    header = figure.add_subplot(outer[0, 0])
    header.set_axis_off()
    header.text(-0.028, 0.55, "a", fontsize=12, fontweight="bold", va="center")
    header.text(
        0.0,
        0.55,
        "Six MCR receptor states occupy distinct static pocket-channel configurations",
        fontsize=10.2,
        fontweight="bold",
        color=INK,
        va="center",
    )
    draw_panel_a(figure, outer[1, 0], metrics, renders)

    legend_ax = figure.add_subplot(outer[2, 0])
    draw_structure_legend(legend_ax)

    bottom_placeholder = figure.add_subplot(outer[3, 0])
    bottom_placeholder.set_axis_off()
    bottleneck_ax = figure.add_axes([0.165, 0.108, 0.300, 0.218])
    draw_bottleneck_axis(bottleneck_ax, metrics)
    panel_tag(bottleneck_ax, "b", x=-0.15, y=1.04)

    connectivity_ax = figure.add_axes([0.575, 0.108, 0.305, 0.218])
    draw_connectivity_axis(connectivity_ax, connectivity, metrics)
    panel_tag(connectivity_ax, "c", x=-0.17, y=1.04)

    figure.text(
        0.045,
        0.020,
        "Static connected-probe descriptors; not ligand-entry kinetics, dynamic opening or 3-NOP affinity. "
        "Corrected REP04 reproduces the frozen channel result.",
        ha="left",
        va="center",
        fontsize=5.8,
        color=MUTED,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F2F4F5", "edgecolor": "none"},
    )
    save_figure(figure, MAIN_STEM, preview=True)
    plt.close(figure)


def assemble_standalone_panels(
    metrics: pd.DataFrame,
    connectivity: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> None:
    PANELS.mkdir(parents=True, exist_ok=True)

    figure = plt.figure(figsize=(7.2, 4.65), facecolor="white")
    grid = figure.add_gridspec(
        3,
        1,
        height_ratios=[0.08, 0.84, 0.08],
        left=0.04,
        right=0.98,
        top=0.98,
        bottom=0.04,
        hspace=0.03,
    )
    header = figure.add_subplot(grid[0, 0])
    header.set_axis_off()
    header.text(
        0.0,
        0.55,
        "Six MCR receptor states occupy distinct static pocket-channel configurations",
        fontsize=10.2,
        fontweight="bold",
        color=INK,
        va="center",
    )
    draw_panel_a(figure, grid[1, 0], metrics, renders)
    legend_ax = figure.add_subplot(grid[2, 0])
    draw_structure_legend(legend_ax)
    save_figure(figure, PANELS / "Figure6_panel_a_v04_editorial")
    plt.close(figure)

    figure, ax = plt.subplots(figsize=(4.25, 3.05), facecolor="white")
    figure.subplots_adjust(left=0.31, right=0.93, top=0.88, bottom=0.21)
    draw_bottleneck_axis(ax, metrics, standalone=True)
    save_figure(figure, PANELS / "Figure6_panel_b_v04_editorial")
    plt.close(figure)

    figure, ax = plt.subplots(figsize=(4.25, 3.05), facecolor="white")
    figure.subplots_adjust(left=0.30, right=0.88, top=0.88, bottom=0.18)
    draw_connectivity_axis(ax, connectivity, metrics)
    save_figure(figure, PANELS / "Figure6_panel_c_v04_editorial")
    plt.close(figure)


def validate_data(
    metrics: pd.DataFrame,
    connectivity: pd.DataFrame,
    renders: dict[str, Image.Image],
) -> pd.DataFrame:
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

    add("representative_count", len(metrics), 6, len(metrics) == 6)
    add("representative_order_membership", sorted(metrics.index.tolist()), sorted(ORDER), sorted(metrics.index.tolist()) == sorted(ORDER))
    for representative, expected in EXPECTED_METRICS.items():
        row = metrics.loc[representative]
        observed = (
            float(row["consensus_bottleneck_median_A"]),
            float(row["consensus_bottleneck_min_A"]),
            float(row["consensus_bottleneck_max_A"]),
            int(row["conditions_open_at_probe1_0A"]),
        )
        passed = all(np.isclose(a, b) for a, b in zip(observed[:3], expected[:3], strict=True)) and observed[3] == expected[3]
        add(f"metrics::{representative}", observed, expected, passed)

    matrix = connectivity_matrix(connectivity)
    for row_index, representative in enumerate(PLOT_ORDER):
        observed_values = matrix[row_index].tolist()
        expected_values = EXPECTED_CONNECTIVITY[representative]
        add(
            f"connectivity::{representative}",
            observed_values,
            expected_values,
            observed_values == expected_values,
        )

    revalidation = pd.read_csv(
        INPUTS / "revalidation_QA/REP04_static_channel_revalidation_QA_v01.tsv", sep="\t"
    )
    add(
        "REP04_revalidation_failures",
        int(revalidation["status"].ne("PASS").sum()),
        0,
        not revalidation["status"].ne("PASS").any(),
    )
    required_revalidation = {
        "corrected_bottleneck_median_A": "1.375",
        "corrected_bottleneck_range_A": "1.35-1.40",
        "corrected_open_at_probe_1p0_all_conditions": "4",
        "corrected_McrG_gate_labels": "120,123",
    }
    indexed_revalidation = revalidation.set_index("check")
    for check, expected in required_revalidation.items():
        observed = str(indexed_revalidation.loc[check, "observed"])
        add(f"REP04::{check}", observed, expected, observed == expected)

    for representative, image in renders.items():
        add(
            f"render_dimensions::{representative}",
            f"{image.width}x{image.height}",
            "2200x2050",
            image.size == (2200, 2050),
        )
        crop = np.asarray(active_site_crop(image).resize((120, 120)), dtype=float)
        add(
            f"active_site_crop_nonblank::{representative}",
            round(float(crop.std()), 3),
            ">10",
            float(crop.std()) > 10,
        )
        center_x, center_y, locator_mode, pixel_count = active_site_locator(image)
        add(
            f"active_site_locator::{representative}",
            f"mode={locator_mode}; center=({center_x:.1f},{center_y:.1f}); gold_pixels={pixel_count}",
            "gold-pixel median or frozen aligned-view fallback",
            locator_mode in {"gold_pixel_median", "fixed_aligned_view_fallback"}
            and 0.35 * image.width < center_x < 0.65 * image.width
            and 0.35 * image.height < center_y < 0.65 * image.height,
        )

    corrected_text = "\n".join(
        path.read_text(errors="ignore") for path in SOURCE.glob("*.tsv")
    )
    add(
        "legacy_fusion_label_absent_from_active_sources",
        "mcrDG-fusion" in corrected_text,
        False,
        "mcrDG-fusion" not in corrected_text,
    )

    qa = pd.DataFrame(checks)
    if qa["status"].ne("PASS").any():
        failed = qa.loc[qa["status"].ne("PASS"), "check"].tolist()
        raise RuntimeError(f"Figure 6 v04 data QA failed: {failed}")
    return qa


def write_source_data(metrics: pd.DataFrame, connectivity: pd.DataFrame) -> None:
    SOURCE_DATA.mkdir(parents=True, exist_ok=True)
    state_rows = []
    for representative in ORDER:
        row = metrics.loc[representative]
        state_rows.append(
            {
                "representative_id": representative,
                "display_label": EXPECTED_LABELS[representative],
                "consensus_bottleneck_median_A": row["consensus_bottleneck_median_A"],
                "consensus_bottleneck_min_A": row["consensus_bottleneck_min_A"],
                "consensus_bottleneck_max_A": row["consensus_bottleneck_max_A"],
                "bottleneck_display": bottleneck_display(
                    representative, float(row["consensus_bottleneck_median_A"])
                ),
                "conditions_open_at_probe1_0A": int(row["conditions_open_at_probe1_0A"]),
                "status_at_probe1_0A": "OPEN" if is_open(row) else "CLOSED",
                "interpretive_boundary": "static connected-probe descriptor",
            }
        )
    pd.DataFrame(state_rows).to_csv(
        SOURCE_DATA / "Figure6a_state_metrics_v04.tsv", sep="\t", index=False
    )

    connectivity.sort_values(["representative_id", "probe_radius_A"]).to_csv(
        SOURCE_DATA / "Figure6c_connectivity_values_v04.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [
            {
                "panel": "a",
                "supported_claim": "Six receptor models occupy distinct static pocket-channel configurations under the frozen connected-probe analysis.",
                "boundary": "The structures and channel maps are model-based static descriptors, not direct ligand-entry observations.",
            },
            {
                "panel": "b",
                "supported_claim": "Consensus maximum connected probe radii differ among the six registered receptor states.",
                "boundary": "REP01 is left-censored below the minimum tested radius of 0.40 A.",
            },
            {
                "panel": "c",
                "supported_claim": "Connectivity across four analysis conditions is robust to probe radius in a receptor-specific pattern.",
                "boundary": "Counts are technical-condition robustness summaries and are not biological replicates.",
            },
            {
                "panel": "all",
                "supported_claim": "Corrected REP04 reproduces the frozen 1.375-A bottleneck and 4/4 connectivity at a 1.0-A probe.",
                "boundary": "No affinity, ligand-entry kinetics or dynamic opening probability is inferred.",
            },
        ]
    ).to_csv(SOURCE_DATA / "Figure6_claim_boundaries_v04.tsv", sep="\t", index=False)


def validate_outputs() -> pd.DataFrame:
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

    stems = [
        MAIN_STEM,
        PANELS / "Figure6_panel_a_v04_editorial",
        PANELS / "Figure6_panel_b_v04_editorial",
        PANELS / "Figure6_panel_c_v04_editorial",
    ]
    for stem in stems:
        for suffix in (".pdf", ".svg", ".png"):
            path = stem.with_suffix(suffix)
            add(
                f"output::{path.name}",
                path.is_file() and path.stat().st_size if path.is_file() else 0,
                ">1000 bytes",
                path.is_file() and path.stat().st_size > 1000,
            )
    preview = OUTPUTS / f"{MAIN_STEM.name}_preview.png"
    add(
        "main_preview",
        preview.is_file() and preview.stat().st_size if preview.is_file() else 0,
        ">1000 bytes",
        preview.is_file() and preview.stat().st_size > 1000,
    )
    with Image.open(MAIN_STEM.with_suffix(".png")) as image:
        add(
            "main_png_dimensions",
            f"{image.width}x{image.height}",
            "4320x3870",
            image.size == (4320, 3870),
        )
        thumbnail = np.asarray(image.resize((240, 240)).convert("RGB"), dtype=float)
        add(
            "main_png_nonblank",
            round(float(thumbnail.std()), 3),
            ">10",
            float(thumbnail.std()) > 10,
        )
    qa = pd.DataFrame(checks)
    if qa["status"].ne("PASS").any():
        failed = qa.loc[qa["status"].ne("PASS"), "check"].tolist()
        raise RuntimeError(f"Figure 6 v04 render QA failed: {failed}")
    return qa


def main() -> None:
    configure_matplotlib()
    OUTPUTS.mkdir(parents=True, exist_ok=True)
    QA.mkdir(parents=True, exist_ok=True)
    metrics, connectivity, renders = load_inputs()
    data_qa = validate_data(metrics, connectivity, renders)
    write_source_data(metrics, connectivity)
    assemble_main(metrics, connectivity, renders)
    assemble_standalone_panels(metrics, connectivity, renders)
    render_qa = validate_outputs()
    pd.concat([data_qa, render_qa], ignore_index=True).to_csv(
        QA / "Figure6_v04_editorial_data_and_render_QA.tsv", sep="\t", index=False
    )
    print(MAIN_STEM.with_suffix(".pdf"))


if __name__ == "__main__":
    main()
