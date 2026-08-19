#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import shutil
from pathlib import Path

import pandas as pd


CORRECTED_CLUSTERS = {"STAR_ANI99_AF50_CL0002", "STAR_ANI99_AF50_CL0029"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_span(value: str) -> tuple[int, int]:
    start, end = str(value).split("-", 1)
    return int(start), int(end)


def corrected_gene_row(
    template: pd.Series,
    gene_name: str,
    family_id: str,
    start: int,
    end: int,
    mcrb_midpoint: float,
    ordinal: int,
) -> pd.Series:
    row = template.copy()
    length = end - start + 1
    midpoint = (start + end) / 2.0
    row["protein_id"] = f"{row['contig_id']}_table11_{gene_name}"
    row["family_id"] = family_id
    row["gene_start"] = start
    row["gene_end"] = end
    row["gene_strand"] = "+"
    row["contig_CDS_ordinal"] = ordinal
    row["MCR_gene_name"] = gene_name
    row["locus_gene_order"] = ordinal
    row["normalized_midpoint_from_mcrB_bp"] = midpoint - mcrb_midpoint
    row["normalized_gene_strand"] = "+"
    row["display_label"] = gene_name
    row["gene_length_bp"] = length
    row["normalized_start_bp"] = midpoint - mcrb_midpoint - length / 2.0
    row["normalized_end_bp"] = midpoint - mcrb_midpoint + length / 2.0
    row["gene_class"] = "MCRII_core"
    row["gene_label"] = gene_name
    row["MCR_locus_type"] = "MCRII_LIKE_BDGA"
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()

    bundle = args.project_dir.resolve()
    root = bundle.parents[2]
    v01 = bundle.parent / "Figure03_HypA_recruitment_v01"
    audit_path = root / "08_in_vivo_3NOP_validation/reference/fine_state_v01/REP04_translation_table_audit_v01.tsv"
    out = bundle / "source_data"
    provenance = bundle / "provenance"
    qa = bundle / "QA"
    out.mkdir(parents=True, exist_ok=True)
    provenance.mkdir(parents=True, exist_ok=True)
    qa.mkdir(parents=True, exist_ok=True)

    if not v01.exists():
        raise FileNotFoundError(f"Figure 3 v01 bundle not found: {v01}")
    if not audit_path.exists():
        raise FileNotFoundError(f"REP04 audit not found: {audit_path}")

    # Preserve every unaffected v01 source file in the correction bundle.
    for source in (v01 / "source_data").iterdir():
        if source.is_file():
            shutil.copy2(source, out / source.name)

    audit = pd.read_csv(audit_path, sep="\t")
    audit = audit.loc[audit["cluster_id"].isin(CORRECTED_CLUSTERS)].copy()
    if len(audit) != 2:
        raise RuntimeError(f"Expected two independent false-fusion loci; observed {len(audit)}")

    trait_v01 = pd.read_csv(v01 / "source_data/Figure3a_MCRII_cluster_trait_source_data_v01.tsv", sep="\t")
    trait_v02 = trait_v01.copy()
    trait_v02.loc[trait_v02["ANI_cluster_id"].isin(CORRECTED_CLUSTERS), "has_mcrDG_fusion_bool"] = False
    trait_v02["annotation_correction_v02"] = trait_v02["ANI_cluster_id"].map(
        lambda value: "TABLE11_FALSE_FUSION_CORRECTED" if value in CORRECTED_CLUSTERS else "UNCHANGED"
    )
    trait_v02.to_csv(out / "Figure3a_MCRII_cluster_trait_source_data_v02.tsv", sep="\t", index=False)

    loci_v01 = pd.read_csv(v01 / "source_data/Figure3b_MCRII_15_locus_summary_v01.tsv", sep="\t")
    loci_v02 = loci_v01.copy()
    mask = loci_v02["cluster_id"].isin(CORRECTED_CLUSTERS)
    loci_v02.loc[mask, "locus_type"] = "MCRII_LIKE_BDGA"
    loci_v02.loc[mask, "has_mcrDG_fusion_bool"] = False
    loci_v02["annotation_correction_v02"] = loci_v02["cluster_id"].map(
        lambda value: "TABLE11_FALSE_FUSION_CORRECTED" if value in CORRECTED_CLUSTERS else "UNCHANGED"
    )
    loci_v02.to_csv(out / "Figure3b_MCRII_15_locus_summary_v02.tsv", sep="\t", index=False)

    genes_v01 = pd.read_csv(v01 / "source_data/Figure3b_MCRII_15_synteny_source_data_v01.tsv", sep="\t")
    corrected_parts: list[pd.DataFrame] = []
    correction_rows: list[dict[str, object]] = []

    for _, audit_row in audit.iterrows():
        analysis_id = str(audit_row["analysis_id"])
        locus_id = str(audit_row["locus_id"])
        locus = genes_v01.loc[genes_v01["MCR_locus_id"].eq(locus_id)].copy()
        fusion = locus.loc[locus["MCR_gene_name"].eq("mcrDG_fusion")]
        mcrb = locus.loc[locus["MCR_gene_name"].eq("mcrB")]
        if len(fusion) != 1 or len(mcrb) != 1:
            raise RuntimeError(f"Unexpected v01 locus structure for {locus_id}")

        fusion_row = fusion.iloc[0]
        original_start, original_end = parse_span(audit_row["meta_mode_composite_coordinates"])
        if (int(fusion_row["gene_start"]), int(fusion_row["gene_end"])) != (original_start, original_end):
            raise RuntimeError(f"Audit/source coordinate mismatch for {locus_id}")

        mcrd_start, mcrd_end = parse_span(audit_row["table11_mcrD_coordinates"])
        mcrg_start, mcrg_end = parse_span(audit_row["table11_mcrG_coordinates"])
        mcrb_midpoint = (float(mcrb.iloc[0]["gene_start"]) + float(mcrb.iloc[0]["gene_end"])) / 2.0
        original_ordinal = int(fusion_row["contig_CDS_ordinal"])

        locus.loc[:, "MCR_locus_type"] = "MCRII_LIKE_BDGA"
        after = pd.to_numeric(locus["contig_CDS_ordinal"], errors="coerce") > original_ordinal
        locus.loc[after, "contig_CDS_ordinal"] = pd.to_numeric(
            locus.loc[after, "contig_CDS_ordinal"], errors="raise"
        ).astype(int) + 1
        after_order = pd.to_numeric(locus["locus_gene_order"], errors="coerce") > original_ordinal
        locus.loc[after_order, "locus_gene_order"] = pd.to_numeric(
            locus.loc[after_order, "locus_gene_order"], errors="raise"
        ).astype(int) + 1
        locus = locus.loc[~locus["MCR_gene_name"].eq("mcrDG_fusion")].copy()

        mcrd = corrected_gene_row(
            fusion_row, "mcrD", "OG0001322", mcrd_start, mcrd_end, mcrb_midpoint, original_ordinal
        )
        mcrg = corrected_gene_row(
            fusion_row, "mcrG", "OG0001336", mcrg_start, mcrg_end, mcrb_midpoint, original_ordinal + 1
        )
        locus = pd.concat([locus, mcrd.to_frame().T, mcrg.to_frame().T], ignore_index=True)
        locus["annotation_correction_v02"] = "TABLE11_FALSE_FUSION_CORRECTED"
        corrected_parts.append(locus)

        correction_rows.append({
            "analysis_id": analysis_id,
            "cluster_id": audit_row["cluster_id"],
            "locus_id": locus_id,
            "v01_composite_call": f"{original_start}-{original_end}",
            "v01_translation_table": int(audit_row["meta_mode_translation_table"]),
            "v02_mcrD_call": f"{mcrd_start}-{mcrd_end}",
            "v02_mcrD_length_bp": mcrd_end - mcrd_start + 1,
            "v02_intergenic_spacer_bp": mcrg_start - mcrd_end - 1,
            "v02_mcrG_call": f"{mcrg_start}-{mcrg_end}",
            "v02_mcrG_length_bp": mcrg_end - mcrg_start + 1,
            "v02_translation_table": int(audit_row["single_mode_translation_table"]),
            "v02_locus_type": "MCRII_LIKE_BDGA",
            "biological_fusion_supported": False,
        })

    unchanged = genes_v01.loc[~genes_v01["MCR_locus_id"].isin(audit["locus_id"])].copy()
    unchanged["annotation_correction_v02"] = "UNCHANGED"
    genes_v02 = pd.concat([unchanged, *corrected_parts], ignore_index=True)
    genes_v02["tree_order"] = pd.to_numeric(genes_v02["tree_order"], errors="raise").astype(int)
    genes_v02["normalized_start_bp"] = pd.to_numeric(genes_v02["normalized_start_bp"], errors="raise")
    genes_v02 = genes_v02.sort_values(["tree_order", "normalized_start_bp", "gene_start"]).reset_index(drop=True)
    genes_v02.to_csv(out / "Figure3b_MCRII_15_synteny_source_data_v02.tsv", sep="\t", index=False)

    correction = pd.DataFrame(correction_rows)
    correction.to_csv(out / "Figure3b_REP04_translation_correction_source_data_v02.tsv", sep="\t", index=False)
    audit.to_csv(provenance / "REP04_translation_table_audit_frozen_v01.tsv", sep="\t", index=False)

    manifest_rows = []
    for path in sorted(out.iterdir()):
        if path.is_file():
            manifest_rows.append({"file": path.name, "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest_rows).to_csv(provenance / "Figure3_v02_source_data_SHA256.tsv", sep="\t", index=False)

    checks = [
        ("corrected_loci", len(correction), 2),
        ("remaining_fusion_gene_rows", int(genes_v02["MCR_gene_name"].eq("mcrDG_fusion").sum()), 0),
        ("remaining_fusion_locus_types", int(genes_v02["MCR_locus_type"].str.contains("FUSION", na=False).sum()), 0),
        ("corrected_mcrD_rows", int((genes_v02["MCR_gene_name"].eq("mcrD") & genes_v02["selected_cluster_id"].isin(CORRECTED_CLUSTERS)).sum()), 2),
        ("corrected_mcrG_rows", int((genes_v02["MCR_gene_name"].eq("mcrG") & genes_v02["selected_cluster_id"].isin(CORRECTED_CLUSTERS)).sum()), 2),
        ("nine_bp_spacers", int(correction["v02_intergenic_spacer_bp"].eq(9).sum()), 2),
        ("trait_fusion_flags", int(trait_v02["has_mcrDG_fusion_bool"].sum()), 0),
        ("locus_summary_fusion_flags", int(loci_v02["has_mcrDG_fusion_bool"].sum()), 0),
    ]
    qa_rows = [
        {"check": name, "observed": observed, "expected": expected, "status": "PASS" if observed == expected else "FAIL"}
        for name, observed, expected in checks
    ]
    qa_df = pd.DataFrame(qa_rows)
    qa_df.to_csv(qa / "Figure3_v02_source_data_validation.tsv", sep="\t", index=False)
    if qa_df["status"].eq("FAIL").any():
        raise RuntimeError("Figure 3 v02 source-data validation failed")


if __name__ == "__main__":
    main()
