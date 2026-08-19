#!/usr/bin/env python3
from __future__ import annotations

import argparse
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
from PIL import Image

try:
    from pypdf import PdfReader
except ImportError:
    PdfReader = None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    bundle = args.project_dir.resolve()
    source = bundle / "source_data"
    outputs = bundle / "outputs"
    qa = bundle / "QA"
    qa.mkdir(parents=True, exist_ok=True)
    stem = "Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v02"

    trait = pd.read_csv(source / "Figure3a_MCRII_cluster_trait_source_data_v02.tsv", sep="\t")
    genes = pd.read_csv(source / "Figure3b_MCRII_15_synteny_source_data_v02.tsv", sep="\t")
    loci = pd.read_csv(source / "Figure3b_MCRII_15_locus_summary_v02.tsv", sep="\t")
    correction = pd.read_csv(source / "Figure3b_REP04_translation_correction_source_data_v02.tsv", sep="\t")
    corrected = genes["annotation_correction_v02"].eq("TABLE11_FALSE_FUSION_CORRECTED")

    checks: list[dict[str, object]] = []

    def add(name: str, observed: object, expected: object, passed: bool) -> None:
        checks.append({"check": name, "observed": observed, "expected": expected, "status": "PASS" if passed else "FAIL"})

    add("MCRII_cluster_count", len(trait), 17, len(trait) == 17)
    add("complete_locus_count", len(loci), 15, len(loci) == 15)
    add("corrected_independent_loci", len(correction), 2, len(correction) == 2)
    add("biological_fusion_gene_rows", int(genes["MCR_gene_name"].eq("mcrDG_fusion").sum()), 0, not genes["MCR_gene_name"].eq("mcrDG_fusion").any())
    add("fusion_locus_flags", int(loci["has_mcrDG_fusion_bool"].sum()), 0, not loci["has_mcrDG_fusion_bool"].any())
    add("corrected_mcrD_rows", int((corrected & genes["MCR_gene_name"].eq("mcrD")).sum()), 2, int((corrected & genes["MCR_gene_name"].eq("mcrD")).sum()) == 2)
    add("corrected_mcrG_rows", int((corrected & genes["MCR_gene_name"].eq("mcrG")).sum()), 2, int((corrected & genes["MCR_gene_name"].eq("mcrG")).sum()) == 2)
    add("nine_bp_intergenic_spacers", int(correction["v02_intergenic_spacer_bp"].eq(9).sum()), 2, correction["v02_intergenic_spacer_bp"].eq(9).all())

    for suffix in ["pdf", "png", "svg"]:
        path = outputs / f"{stem}.{suffix}"
        add(f"exists_{suffix}", path.exists(), True, path.exists())
        if path.exists():
            add(f"nonempty_{suffix}", path.stat().st_size, ">1000", path.stat().st_size > 1000)

    png = outputs / f"{stem}.png"
    if png.exists():
        with Image.open(png) as image:
            add("png_width", image.width, ">=4000", image.width >= 4000)
            add("png_height", image.height, ">=5000", image.height >= 5000)
    pdf = outputs / f"{stem}.pdf"
    if pdf.exists():
        if PdfReader is not None:
            reader = PdfReader(str(pdf))
            pages = len(reader.pages)
            encrypted = bool(reader.is_encrypted)
        else:
            info = subprocess.run(["pdfinfo", str(pdf)], check=True, capture_output=True, text=True).stdout
            fields = {
                key.strip(): value.strip()
                for line in info.splitlines()
                if ":" in line
                for key, value in [line.split(":", 1)]
            }
            pages = int(fields["Pages"])
            encrypted = fields.get("Encrypted", "no").lower().startswith("yes")
        add("pdf_pages", pages, 1, pages == 1)
        add("pdf_encrypted", encrypted, False, not encrypted)
    svg = outputs / f"{stem}.svg"
    if svg.exists():
        try:
            ET.parse(svg)
            svg_text = svg.read_text(encoding="utf-8")
            add("svg_parse", "valid", "valid", True)
            add("obsolete_fusion_label_absent", "mcrDG fusion" in svg_text, False, "mcrDG fusion" not in svg_text)
            add("split_mcrD_label_present", ">mcrD<" in svg_text, True, ">mcrD<" in svg_text)
            add("split_mcrG_label_present", ">mcrG<" in svg_text, True, ">mcrG<" in svg_text)
        except Exception as exc:
            add("svg_parse", str(exc), "valid", False)

    panel_files = sorted((outputs / "panels").glob("Figure3?_panel_v02.png"))
    add("individual_panel_pngs", len(panel_files), 5, len(panel_files) == 5)
    result = pd.DataFrame(checks)
    result.to_csv(qa / "Figure3_final_validation_v02.tsv", sep="\t", index=False)
    if result["status"].eq("FAIL").any():
        raise SystemExit("Figure 3 v02 validation failed; inspect QA/Figure3_final_validation_v02.tsv")


if __name__ == "__main__":
    main()
