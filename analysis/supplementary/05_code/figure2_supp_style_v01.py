from __future__ import annotations

import os
import matplotlib as mpl

COL = {
    "blue": "#2F5D7C",
    "orange": "#D38445",
    "teal": "#3B7F78",
    "green": "#6B9A78",
    "dark": "#222222",
    "mid": "#6F7478",
    "light": "#D7DADD",
    "pale": "#EEF0F1",
    "bluegrey": "#91A9B4",
    "belowmq": "#8EA7B8",
    "mq": "#D38445",
    "hq": "#6B9A78",
}


def setup_style(base_font: float = 7.0) -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Arimo", "Liberation Sans", "DejaVu Sans"],
        "font.size": base_font,
        "axes.titlesize": base_font + 1.2,
        "axes.titleweight": "bold",
        "axes.labelsize": base_font + 0.1,
        "xtick.labelsize": base_font - 0.6,
        "ytick.labelsize": base_font - 0.6,
        "legend.fontsize": base_font - 0.9,
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def clean_axis(ax, keep_left: bool = True, keep_bottom: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(keep_left)
    ax.spines["bottom"].set_visible(keep_bottom)
    ax.tick_params(direction="out", pad=2)


def panel_label(ax, letter: str, x: float = -0.10, y: float = 1.06) -> None:
    mode = os.environ.get("MB_MCR_PANEL_CASE", "lower").lower()
    shown = letter.upper() if mode == "upper" else letter.lower()
    ax.text(x, y, shown, transform=ax.transAxes, fontsize=9.0,
            fontweight="bold", va="top", ha="left")
