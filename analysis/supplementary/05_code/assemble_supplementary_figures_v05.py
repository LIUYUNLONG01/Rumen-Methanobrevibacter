#!/usr/bin/env python3
"""Build the correction-aware supplementary figure set (v05)."""
from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "01_submission_ready"
WORK = ROOT / "work"
OUT.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

FROZEN = ROOT / "frozen_inputs"
V04 = FROZEN / "v04"
F7 = FROZEN / "figure7_static"
F6 = FROZEN / "figure6_structure"
PITTA = FROZEN / "pitta_outputs"

FONT = font_manager.findfont(font_manager.FontProperties(family="Arial"))
FONT_BOLD = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"))

COL = {
    "ink": "#24323D",
    "mid": "#687681",
    "blue": "#2D5F88",
    "teal": "#128F83",
    "orange": "#D9772B",
    "amber": "#D99A00",
    "purple": "#7352A3",
    "red": "#C62942",
    "grid": "#DCE3E7",
}

mpl.rcParams.update({
    "font.family": "Arial",
    "font.size": 7.2,
    "axes.titlesize": 8.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.2,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "axes.linewidth": 0.65,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def copy_family(src_stem: Path, dst_stem: Path, suffixes=(".pdf", ".svg", ".png", ".tiff")) -> None:
    for suffix in suffixes:
        src = src_stem.with_suffix(suffix)
        if src.exists():
            shutil.copy2(src, dst_stem.with_suffix(suffix))


def save_figure(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".pdf"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})


def crop_white(im: Image.Image, pad: int = 14) -> Image.Image:
    rgb = np.asarray(im.convert("RGB"))
    mask = np.min(rgb, axis=2) < 246
    ys, xs = np.where(mask)
    if len(xs) == 0:
        return im
    x0, x1 = max(0, int(xs.min()) - pad), min(im.width, int(xs.max()) + pad + 1)
    y0, y1 = max(0, int(ys.min()) - pad), min(im.height, int(ys.max()) + pad + 1)
    return im.crop((x0, y0, x1, y1))


def clean_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(width=0.65, length=2.8)


def panel_label(ax: plt.Axes, label: str, x=-0.12, y=1.08) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=10.2, fontweight="bold", va="top", ha="left")


def make_s3() -> None:
    image_root = F6 / "rendered"
    paths = {rep: image_root / f"Figure6a_{rep}_full_complex_v02.png" for rep in ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]}
    labels = {
        "REP01": "paired MCRI",
        "REP02": "paired MCRII",
        "REP03": "C452A MCRII",
        "REP04": "HAP0127 dual-background MCRII",
        "REP05": "MCRI-only",
        "REP06": "MCRII-only",
    }
    images = {}
    for rep, path in paths.items():
        corrected_rep04 = WORK / "rendered/REP04_corrected_full_complex_test_v05.png"
        im = Image.open(corrected_rep04 if rep == "REP04" else path).convert("RGB")
        images[rep] = crop_white(im, pad=24)

    metrics_path = F6 / "Figure6c_phase2a_v01/source_data/Figure6c_state_region_metrics_v01.tsv"
    matrix_path = F6 / "Figure6c_phase2a_v01/source_data/Figure6c_pairwise_F430_first_shell_CA_RMSD_matrix_v01.tsv"
    met = pd.read_csv(metrics_path, sep="\t")
    met = met[met.region == "F430_first_shell"].copy()
    met["display_label"] = met.representative_id.map(labels)
    ref_rg = float(met.loc[met.representative_id == "REP01", "CA_radius_of_gyration_A"].iloc[0])
    met["delta_rg"] = met.CA_radius_of_gyration_A - ref_rg
    met = met.set_index("representative_id").loc[["REP06", "REP05", "REP04", "REP03", "REP02", "REP01"]].reset_index()

    mat_df = pd.read_csv(matrix_path, sep="\t", index_col=0)
    order = ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]
    mat = mat_df.loc[order, order].to_numpy(float)

    fig = plt.figure(figsize=(183 / 25.4, 205 / 25.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.12, 0.90], left=0.055, right=0.970, top=0.920, bottom=0.075, hspace=0.20)

    top = gs[0].subgridspec(2, 3, wspace=0.035, hspace=0.16)
    reps = ["REP01", "REP02", "REP03", "REP04", "REP05", "REP06"]
    for i, rep in enumerate(reps):
        ax = fig.add_subplot(top[i // 3, i % 3])
        ax.imshow(images[rep])
        ax.axis("off")
        ax.text(0.00, 1.015, rep, transform=ax.transAxes, fontweight="bold", fontsize=7.4, va="bottom")
        fs = 5.7 if rep == "REP04" else 6.2
        ax.text(0.25, 1.015, labels[rep], transform=ax.transAxes, fontweight="bold", fontsize=fs, va="bottom")
    fig.text(0.012, 0.982, "a", fontsize=11, fontweight="bold", va="top")
    fig.text(0.045, 0.982, "Corrected 1MRO-anchored MCR assemblies", fontsize=9.4, fontweight="bold", va="top")
    legend = [
        mpl.patches.Patch(color="#146D70", label="McrA"),
        mpl.patches.Patch(color="#4F6B8C", label="McrB"),
        mpl.patches.Patch(color="#E88C2D", label="McrG"),
        mpl.patches.Patch(color="#F2B814", label="F430"),
        mpl.patches.Patch(color="#5A2B7A", label="Ni"),
    ]
    fig.legend(handles=legend, ncol=5, frameon=False, loc="upper right", bbox_to_anchor=(0.970, 0.985), handlelength=1.2, columnspacing=0.9, fontsize=6.2)

    bottom = gs[1].subgridspec(1, 4, width_ratios=[0.86, 0.86, 0.86, 1.65], wspace=0.55)
    colors = {"REP01": "#2D6FAE", "REP02": "#D9772B", "REP03": "#7352A3", "REP04": "#158F76", "REP05": "#1C91A8", "REP06": "#C94B2C"}
    specs = [
        ("CA_RMSD_to_REP01_A", "RMSD to REP01 (Å)", (0, 0.8)),
        ("CA_median_displacement_to_REP01_A", "Median Cα shift (Å)", (0, 0.72)),
        ("delta_rg", "Δ shell Rg (Å)", (-0.14, 0.04)),
    ]
    for j, (col, title, xlim) in enumerate(specs):
        ax = fig.add_subplot(bottom[0, j])
        y = np.arange(len(met))
        for yi, row in zip(y, met.itertuples()):
            ax.hlines(yi, xlim[0], getattr(row, col), color="#C8D1D6", lw=0.8)
            ax.scatter(getattr(row, col), yi, s=20, color=colors[row.representative_id], edgecolor="white", lw=0.4, zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels(met.representative_id if j == 0 else [])
        ax.set_xlim(*xlim)
        ax.set_title(title, pad=5)
        ax.grid(axis="x", color=COL["grid"], lw=0.55)
        clean_axis(ax)
        if j == 0:
            panel_label(ax, "b", x=-0.26, y=1.12)

    ax_h = fig.add_subplot(bottom[0, 3])
    im = ax_h.imshow(mat, cmap="Blues", vmin=0, vmax=0.75, aspect="equal")
    for i in range(len(order)):
        for j in range(len(order)):
            color = "white" if mat[i, j] > 0.50 else COL["ink"]
            ax_h.text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=5.2, color=color)
    ax_h.set_xticks(range(6), order, rotation=38, ha="right")
    ax_h.set_yticks(range(6), [labels[x] for x in order])
    ax_h.set_title("Pairwise first-shell Cα RMSD (Å)", pad=5)
    for spine in ax_h.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(im, ax=ax_h, fraction=0.046, pad=0.03)
    cbar.ax.tick_params(labelsize=5.5, width=0.5, length=2)
    cbar.set_label("RMSD (Å)", fontsize=6.2)

    fig.text(0.045, 0.028,
             "The registered false REP04 extension is 35.77 Å from the 5-Å F430 shell; its removal does not alter these local shell coordinates. Pairwise RMSD: 0.27–0.73 Å.",
             fontsize=5.8, color=COL["mid"], ha="left")
    save_figure(fig, OUT / "SupplementaryFigureS3_corrected_MCR_assemblies_F430_shell_v05")
    plt.close(fig)


def patch_pocket_atlas() -> None:
    src = F7 / "figures/main/Figure5_labelled_F430_3NOP_structures_v02.png"
    im = Image.open(src).convert("RGB")
    draw = ImageDraw.Draw(im)
    # Replace only the superseded REP04 display label; the local site is unchanged by the remote truncation.
    draw.rectangle((600, 2240, 1900, 2385), fill="white")
    font = ImageFont.truetype(FONT, 50)
    draw.text((620, 2260), "HAP0127 dual-background MCRII", font=font, fill=(104, 114, 124))
    patched = WORK / "SupplementaryFigureS6_corrected_pocket_atlas_v05_master.png"
    im.save(patched, dpi=(600, 600))

    fig = plt.figure(figsize=(183 / 25.4, 142 / 25.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(im)
    ax.axis("off")
    save_figure(fig, OUT / "SupplementaryFigureS6_corrected_F430_3NOP_pocket_atlas_v05")
    plt.close(fig)


def main() -> None:
    copy_family(
        V04 / "SupplementaryFigureS1_pangenome_robustness_v04",
        OUT / "SupplementaryFigureS1_pangenome_robustness_v05",
    )
    copy_family(
        FROZEN / "SupplementaryFigureS2_MCRII_association_diagnostics_v05",
        OUT / "SupplementaryFigureS2_MCRII_association_diagnostics_v05",
    )
    make_s3()
    copy_family(
        V04 / "SupplementaryFigureS5_corrected_static_channel_v04",
        OUT / "SupplementaryFigureS4_corrected_static_channel_v05",
    )
    copy_family(
        F7 / "figures/main/Figure4_F430_local_refinement_v02",
        OUT / "SupplementaryFigureS5_F430_local_refinement_v05",
    )
    patch_pocket_atlas()
    copy_family(
        F7 / "figures/main/Figure6_pocket_residue_differences_v02",
        OUT / "SupplementaryFigureS7_residue_level_gating_v05",
    )
    copy_family(
        V04 / "SupplementaryFigureS15_REP04_correction_audit_v04",
        OUT / "SupplementaryFigureS8_REP04_correction_release_audit_v05",
    )
    copy_family(
        PITTA / "ExtendedData11_Pitta_recruitment_estimability_and_model_QA_v01",
        OUT / "SupplementaryFigureS9_Pitta_recruitment_estimability_diagnostics_v05",
    )
    copy_family(
        PITTA / "ExtendedData12_Pitta_fine_MCR_state_identifiability_v01",
        OUT / "SupplementaryFigureS10_Pitta_fine_state_identifiability_v05",
    )


if __name__ == "__main__":
    main()
