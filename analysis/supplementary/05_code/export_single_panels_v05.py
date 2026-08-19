#!/usr/bin/env python3
"""Export high-resolution panel crops from the frozen v05 composites."""

from pathlib import Path

from PIL import Image


PACKAGE = Path(__file__).resolve().parents[1]
READY = PACKAGE / "01_submission_ready"
OUT = PACKAGE / "03_single_panels"
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    1: "SupplementaryFigureS1_pangenome_robustness_v05.png",
    2: "SupplementaryFigureS2_MCRII_association_diagnostics_v05.png",
    3: "SupplementaryFigureS3_corrected_MCR_assemblies_F430_shell_v05.png",
    4: "SupplementaryFigureS4_corrected_static_channel_v05.png",
    5: "SupplementaryFigureS5_F430_local_refinement_v05.png",
    6: "SupplementaryFigureS6_corrected_F430_3NOP_pocket_atlas_v05.png",
    7: "SupplementaryFigureS7_residue_level_gating_v05.png",
    8: "SupplementaryFigureS8_REP04_correction_release_audit_v05.png",
    9: "SupplementaryFigureS9_Pitta_recruitment_estimability_diagnostics_v05.png",
    10: "SupplementaryFigureS10_Pitta_fine_state_identifiability_v05.png",
}

# Normalized left, top, right, bottom. Small overlaps preserve axes and shared legends.
CROPS = {
    1: {"a": (0.00, 0.00, 0.55, 0.52), "b": (0.50, 0.00, 1.00, 0.52),
        "c": (0.00, 0.45, 0.55, 1.00), "d": (0.50, 0.45, 1.00, 1.00)},
    2: {"a": (0.00, 0.00, 0.30, 0.35), "b": (0.28, 0.00, 0.57, 0.35),
        "c": (0.54, 0.00, 1.00, 0.37), "d": (0.00, 0.33, 1.00, 1.00)},
    3: {"a": (0.00, 0.00, 1.00, 0.55), "b": (0.00, 0.52, 1.00, 1.00)},
    4: {"a": (0.03, 0.045, 0.335, 0.31), "b": (0.34, 0.045, 0.65, 0.31),
        "c": (0.655, 0.045, 0.97, 0.31), "d": (0.03, 0.285, 0.335, 0.55),
        "e": (0.34, 0.285, 0.65, 0.55), "f": (0.655, 0.285, 0.97, 0.55),
        "g": (0.00, 0.53, 1.00, 0.98)},
    5: {"a": (0.00, 0.04, 0.475, 0.53), "b": (0.50, 0.04, 1.00, 0.53),
        "c": (0.00, 0.47, 0.475, 1.00), "d": (0.50, 0.47, 1.00, 1.00)},
    6: {"a": (0.04, 0.06, 0.325, 0.52), "b": (0.345, 0.06, 0.645, 0.52),
        "c": (0.67, 0.06, 0.97, 0.52), "d": (0.04, 0.45, 0.335, 0.90),
        "e": (0.345, 0.45, 0.645, 0.90), "f": (0.67, 0.45, 0.97, 0.90)},
    7: {"a": (0.03, 0.03, 0.53, 0.55), "b": (0.47, 0.03, 0.98, 0.55),
        "c": (0.03, 0.48, 0.98, 0.99)},
    8: {"a": (0.00, 0.04, 0.52, 0.52), "b": (0.48, 0.04, 1.00, 0.52),
        "c": (0.00, 0.47, 0.52, 1.00), "d": (0.48, 0.47, 1.00, 1.00)},
    9: {"a": (0.02, 0.03, 0.51, 0.27), "b": (0.48, 0.03, 0.99, 0.27),
        "c": (0.02, 0.23, 0.51, 0.49), "d": (0.48, 0.23, 0.99, 0.49),
        "e": (0.02, 0.45, 0.51, 0.72), "f": (0.48, 0.45, 0.99, 0.72),
        "g": (0.02, 0.73, 0.51, 0.96), "h": (0.48, 0.73, 0.99, 0.96)},
    10: {"a": (0.02, 0.04, 0.98, 0.37), "b": (0.02, 0.34, 0.52, 0.72),
         "c": (0.48, 0.34, 0.98, 0.72), "d": (0.02, 0.69, 0.98, 0.98)},
}

manifest = ["figure\tpanel\tsource_png\tleft_px\ttop_px\tright_px\tbottom_px\twidth_px\theight_px"]
for figure, filename in FILES.items():
    with Image.open(READY / filename) as source:
        image = source.convert("RGB")
        panel_dir = OUT / f"SupplementaryFigureS{figure}"
        panel_dir.mkdir(parents=True, exist_ok=True)
        for panel, box in CROPS[figure].items():
            left = max(0, round(box[0] * image.width))
            top = max(0, round(box[1] * image.height))
            right = min(image.width, round(box[2] * image.width))
            bottom = min(image.height, round(box[3] * image.height))
            crop = image.crop((left, top, right, bottom))
            stem = panel_dir / f"SupplementaryFigureS{figure}_panel_{panel}_v05"
            crop.save(stem.with_suffix(".png"), dpi=(600, 600), optimize=True)
            crop.save(stem.with_suffix(".tiff"), dpi=(600, 600), compression="tiff_lzw")
            manifest.append(
                f"S{figure}\t{panel}\t{filename}\t{left}\t{top}\t{right}\t{bottom}\t{crop.width}\t{crop.height}"
            )

(OUT / "single_panel_manifest_v05.tsv").write_text("\n".join(manifest) + "\n")
print(f"Exported {len(manifest) - 1} panel crops")
