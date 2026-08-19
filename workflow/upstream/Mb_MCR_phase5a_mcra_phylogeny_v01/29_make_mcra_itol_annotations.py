#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def dominant_locus(text: str) -> str:
    counts = {}
    for item in str(text).split("|"):
        if ":" not in item:
            continue
        key, value = item.rsplit(":", 1)
        counts[key] = int(value)
    if not counts:
        return "UNRESOLVED"
    return max(counts, key=lambda key: (counts[key], key))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "06_mcra_phylogeny" / "01_curated_inputs"
    out = analysis / "06_mcra_phylogeny" / "03_itol"
    out.mkdir(parents=True, exist_ok=True)

    summary = pd.read_csv(
        root / "mcrA_haplotype_summary_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    summary["protein_count"] = pd.to_numeric(
        summary["protein_count"]
    )
    summary["dominant_locus"] = summary[
        "locus_type_counts"
    ].map(dominant_locus)

    color_map = {
        "MCRI_LIKE_BDCGA": "#3B6FB6",
        "MCRII_LIKE_BDGA": "#D98E32",
        "MCRII_LIKE_BDGA_DG_FUSION": "#A64B9C",
        "CORE_ABG_OTHER": "#6C9E57",
        "MCRA_FRAGMENTED_LOCUS": "#8A8A8A",
        "UNRESOLVED": "#BDBDBD",
    }

    with (
        out / "itol_mcrA_locus_type_colorstrip.txt"
    ).open("w", encoding="utf-8") as handle:
        handle.write("DATASET_COLORSTRIP\n")
        handle.write("SEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tMCR locus type\n")
        handle.write("COLOR\t#000000\n")
        handle.write("LEGEND_TITLE\tMCR locus type\n")
        handle.write(
            "LEGEND_SHAPES\t" + "\t".join(
                "1" for _ in color_map
            ) + "\n"
        )
        handle.write(
            "LEGEND_COLORS\t"
            + "\t".join(color_map.values())
            + "\n"
        )
        handle.write(
            "LEGEND_LABELS\t"
            + "\t".join(color_map.keys())
            + "\n"
        )
        handle.write("DATA\n")
        for _, row in summary.iterrows():
            locus = row["dominant_locus"]
            handle.write(
                f"{row['haplotype_id']}\t"
                f"{color_map.get(locus, '#BDBDBD')}\t"
                f"{locus}\n"
            )

    with (
        out / "itol_mcrA_haplotype_size_bar.txt"
    ).open("w", encoding="utf-8") as handle:
        handle.write("DATASET_SIMPLEBAR\n")
        handle.write("SEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tHaplotype protein count\n")
        handle.write("COLOR\t#555555\n")
        handle.write("DATA\n")
        for _, row in summary.iterrows():
            handle.write(
                f"{row['haplotype_id']}\t"
                f"{row['protein_count']}\n"
            )

    with (
        out / "itol_mcrA_tip_labels.txt"
    ).open("w", encoding="utf-8") as handle:
        handle.write("LABELS\n")
        handle.write("SEPARATOR TAB\n")
        handle.write("DATA\n")
        for _, row in summary.iterrows():
            label = (
                f"{row['haplotype_id']} | "
                f"{row['representative_analysis_id']} | "
                f"n={row['protein_count']}"
            )
            handle.write(
                f"{row['haplotype_id']}\t{label}\n"
            )

    print(f"Created iTOL annotations in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
