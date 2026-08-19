#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd
from Bio import Phylo


def parse_support(value: object) -> tuple[float | None, float | None]:
    text = "" if value is None else str(value).strip()
    if "/" not in text:
        return None, None
    left, right = text.split("/", 1)
    try:
        return float(left), float(right)
    except ValueError:
        return None, None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "06_mcrabg_phylogeny"
    inputs = root / "01_inputs"
    tree_path = (
        root
        / "02_tree"
        / "McrABG_locus_haplotypes.treefile"
    )
    out = root / "03_reference_annotation"
    out.mkdir(parents=True, exist_ok=True)

    haps = pd.read_csv(
        inputs / "mcrABG_haplotype_summary_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    members = pd.read_csv(
        inputs / "mcrABG_haplotype_member_map_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    tree = Phylo.read(tree_path, "newick")
    tips = {tip.name for tip in tree.get_terminals()}

    cultured = members[
        members["analysis_id"].str.startswith(
            "Hungate1000_JGI_reference_"
        )
    ].copy()

    mrtii = sorted(
        set(
            cultured.loc[
                cultured["locus_type"].isin(
                    [
                        "MCRII_LIKE_BDGA",
                        "MCRII_LIKE_BDGA_DG_FUSION",
                    ]
                ),
                "mcrABG_haplotype_id",
            ]
        )
        & tips
    )
    mcri = sorted(
        set(
            cultured.loc[
                cultured["locus_type"]
                == "MCRI_LIKE_BDCGA",
                "mcrABG_haplotype_id",
            ]
        )
        & tips
    )

    if len(mrtii) < 2:
        raise SystemExit(
            f"Insufficient cultured MCRII anchors: {mrtii}"
        )
    if len(mcri) < 2:
        raise SystemExit(
            f"Insufficient cultured MCRI anchors: {mcri}"
        )

    clade = tree.common_ancestor(mrtii)
    descendants = {
        tip.name for tip in clade.get_terminals()
    }
    overlap = descendants & set(mcri)
    if overlap:
        raise SystemExit(
            f"MCRII clade includes MCRI anchors: {overlap}"
        )

    sh_alrt, ufboot = parse_support(clade.name)

    haps["in_McrABG_reference_MCRII_clade"] = haps[
        "mcrABG_haplotype_id"
    ].isin(descendants)
    haps["McrABG_reference_clade_SH_aLRT"] = sh_alrt
    haps["McrABG_reference_clade_UFBoot"] = ufboot
    haps.to_csv(
        out / "McrABG_haplotype_reference_annotation_v01.tsv",
        sep="\t",
        index=False,
    )

    member_annotation = members.merge(
        haps[
            [
                "mcrABG_haplotype_id",
                "in_McrABG_reference_MCRII_clade",
            ]
        ],
        on="mcrABG_haplotype_id",
        how="left",
        validate="many_to_one",
    )
    member_annotation["locus_tree_discordance"] = (
        (
            member_annotation[
                "in_McrABG_reference_MCRII_clade"
            ]
            & member_annotation[
                "locus_type"
            ].eq("MCRI_LIKE_BDCGA")
        )
        |
        (
            ~member_annotation[
                "in_McrABG_reference_MCRII_clade"
            ]
            & member_annotation[
                "locus_type"
            ].isin(
                [
                    "MCRII_LIKE_BDGA",
                    "MCRII_LIKE_BDGA_DG_FUSION",
                ]
            )
        )
    )
    member_annotation.to_csv(
        out / "McrABG_locus_reference_annotation_v01.tsv",
        sep="\t",
        index=False,
    )

    old_proteins = pd.read_csv(
        analysis
        / "06_mcra_phylogeny"
        / "04_reference_clade_annotation"
        / "mcrA_protein_reference_clade_annotation_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )[
        [
            "locus_id",
            "protein_id",
            "provisional_paralog_class",
            "in_reference_MrtA_clade",
        ]
    ].drop_duplicates("locus_id")

    comparison = member_annotation.merge(
        old_proteins,
        on="locus_id",
        how="left",
        validate="one_to_one",
    )
    comparison.to_csv(
        out / "McrA_tree_vs_McrABG_tree_comparison_v01.tsv",
        sep="\t",
        index=False,
    )

    summary = [
        ("McrABG_tree_haplotypes", len(tips)),
        ("cultured_MCRII_anchor_haplotypes", len(mrtii)),
        ("cultured_MCRI_anchor_haplotypes", len(mcri)),
        ("reference_MCRII_clade_haplotypes", len(descendants)),
        ("reference_MCRII_clade_SH_aLRT", sh_alrt),
        ("reference_MCRII_clade_UFBoot", ufboot),
        (
            "MCRI_anchor_overlap",
            len(overlap),
        ),
        (
            "locus_tree_discordances",
            int(
                member_annotation[
                    "locus_tree_discordance"
                ].sum()
            ),
        ),
    ]
    with (
        out / "McrABG_reference_clade_QA_v01.tsv"
    ).open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(["metric", "value"])
        writer.writerows(summary)

    for key, value in summary:
        print(f"{key}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
