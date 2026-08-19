#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO


FASTA_SUFFIXES = (
    ".fasta.gz",
    ".fna.gz",
    ".fa.gz",
    ".fas.gz",
    ".fasta",
    ".fna",
    ".fa",
    ".fas",
    ".faa",
)


def strip_fasta_suffix(value: object) -> str:
    name = Path(str(value).strip()).name
    lower = name.lower()

    for suffix in FASTA_SUFFIXES:
        if lower.endswith(suffix):
            return name[: -len(suffix)]

    return Path(name).stem


def find_column(
    dataframe: pd.DataFrame,
    candidates: list[str],
) -> str:
    normalized = {
        re.sub(r"[^a-z0-9]+", "", column.lower()): column
        for column in dataframe.columns
    }

    for candidate in candidates:
        key = re.sub(
            r"[^a-z0-9]+",
            "",
            candidate.lower(),
        )
        if key in normalized:
            return normalized[key]

    raise ValueError(
        f"None of the candidate columns were found: {candidates}; "
        f"observed={list(dataframe.columns)}"
    )


def open_fasta(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(
            path,
            "rt",
            encoding="utf-8",
        )
    return path.open(
        "r",
        encoding="utf-8",
    )


def n_stat(
    lengths: list[int],
    fraction: float,
) -> tuple[int, int]:
    target = sum(lengths) * fraction
    cumulative = 0

    for ordinal, length in enumerate(
        sorted(lengths, reverse=True),
        start=1,
    ):
        cumulative += length
        if cumulative >= target:
            return length, ordinal

    return 0, 0


def assembly_stats(
    analysis_id: str,
    fasta_path: Path,
) -> dict:
    lengths = []
    gc = 0
    atgc = 0
    ambiguous = 0

    with open_fasta(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequence = str(record.seq).upper()
            length = len(sequence)
            lengths.append(length)

            counts = {
                base: sequence.count(base)
                for base in ("A", "T", "G", "C")
            }
            gc += counts["G"] + counts["C"]
            atgc += sum(counts.values())
            ambiguous += length - sum(counts.values())

    if not lengths:
        raise ValueError(
            f"No sequences found in {fasta_path}"
        )

    n50, l50 = n_stat(lengths, 0.50)
    n90, l90 = n_stat(lengths, 0.90)

    return {
        "analysis_id": analysis_id,
        "assembly_total_bp": sum(lengths),
        "assembly_contigs": len(lengths),
        "assembly_N50_bp": n50,
        "assembly_L50": l50,
        "assembly_N90_bp": n90,
        "assembly_L90": l90,
        "assembly_max_contig_bp": max(lengths),
        "assembly_min_contig_bp": min(lengths),
        "assembly_mean_contig_bp": (
            sum(lengths) / len(lengths)
        ),
        "assembly_GC_percent": (
            100.0 * gc / atgc
            if atgc > 0
            else math.nan
        ),
        "assembly_ambiguous_bp": ambiguous,
    }


def completeness_bin(value: float) -> str:
    if value >= 95:
        return "95-100"
    if value >= 90:
        return "90-<95"
    if value >= 80:
        return "80-<90"
    if value >= 70:
        return "70-<80"
    if value >= 50:
        return "50-<70"
    return "<50"


def quality_tier(
    completeness: float,
    contamination: float,
) -> str:
    if completeness >= 90 and contamination <= 5:
        return "HQ_ANALYSIS_90_5"
    if completeness >= 70 and contamination <= 10:
        return "MQ_ANALYSIS_70_10"
    return "BELOW_MQ"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    quality_report = (
        analysis
        / "08_quality_taxonomy"
        / "01_checkm2_all1119"
        / "quality_report.tsv"
    )
    manifest_path = (
        analysis
        / "01_manifest"
        / "MCR_input_manifest_snapshot_v10_v01.tsv"
    )
    mcr_status_path = (
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "05_operon_summary"
        / "genome_level_mcr_summary_v03.tsv"
    )
    copies_path = (
        analysis
        / "06_mcra_phylogeny"
        / "01_curated_inputs"
        / "mcrA_copy_number_by_genome_v01.tsv"
    )
    star_members_path = (
        analysis
        / "07_ani_dereplication"
        / "04_representative_centered_clusters"
        / "star_ANI99_AF50_members_with_metadata_v02.tsv"
    )
    abg_loci_path = (
        analysis
        / "06_mcrabg_phylogeny"
        / "03_reference_annotation_v02_unrooted"
        / "McrABG_locus_unrooted_anchor_annotation_v02.tsv"
    )

    out = (
        analysis
        / "08_quality_taxonomy"
        / "02_quality_master"
    )
    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    quality = pd.read_csv(
        quality_report,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    name_column = find_column(
        quality,
        ["Name", "Genome", "Bin Id", "Bin_Id"],
    )
    completeness_column = find_column(
        quality,
        ["Completeness"],
    )
    contamination_column = find_column(
        quality,
        ["Contamination"],
    )

    quality["analysis_id"] = quality[
        name_column
    ].map(strip_fasta_suffix)
    quality["checkm2_completeness"] = pd.to_numeric(
        quality[completeness_column],
        errors="raise",
    )
    quality["checkm2_contamination"] = pd.to_numeric(
        quality[contamination_column],
        errors="raise",
    )

    if quality["analysis_id"].duplicated().any():
        duplicates = quality.loc[
            quality["analysis_id"].duplicated(
                keep=False
            ),
            "analysis_id",
        ].tolist()
        raise SystemExit(
            f"Duplicated CheckM2 analysis IDs: {duplicates[:20]}"
        )

    manifest = pd.read_csv(
        manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if manifest["analysis_id"].duplicated().any():
        raise SystemExit(
            "Manifest contains duplicated analysis_id values"
        )

    manifest_ids = set(manifest["analysis_id"])
    quality_ids = set(quality["analysis_id"])

    if manifest_ids != quality_ids:
        pd.DataFrame(
            [
                {
                    "category": "MISSING_FROM_CHECKM2",
                    "analysis_id": item,
                }
                for item in sorted(
                    manifest_ids - quality_ids
                )
            ]
            + [
                {
                    "category": "UNEXPECTED_IN_CHECKM2",
                    "analysis_id": item,
                }
                for item in sorted(
                    quality_ids - manifest_ids
                )
            ]
        ).to_csv(
            out / "checkm2_manifest_mismatch_v01.tsv",
            sep="\t",
            index=False,
        )
        raise SystemExit(
            "CheckM2 and manifest genome sets differ"
        )

    stats_rows = []
    for ordinal, (_, row) in enumerate(
        manifest.iterrows(),
        start=1,
    ):
        fasta = Path(
            row["source_snapshot_fasta"]
        )
        if not fasta.exists():
            raise FileNotFoundError(fasta)

        stats_rows.append(
            assembly_stats(
                analysis_id=row["analysis_id"],
                fasta_path=fasta,
            )
        )

        if ordinal % 100 == 0 or ordinal == len(manifest):
            print(
                f"[INFO] Assembly statistics: "
                f"{ordinal}/{len(manifest)}"
            )

    assembly = pd.DataFrame(stats_rows)

    status = pd.read_csv(
        mcr_status_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    status_columns = [
        "analysis_id",
        "mcr_genome_status",
        "full_BDCGA_clusters",
        "core_ABG_clusters",
        "total_mcr_clusters",
        "n_mcrA_hits",
        "n_mcrB_hits",
        "n_mcrG_hits",
        "n_mcrC_hits",
        "n_mcrD_hits",
    ]
    status = status[
        [
            column
            for column in status_columns
            if column in status.columns
        ]
    ]

    copies = pd.read_csv(
        copies_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )[
        [
            "analysis_id",
            "all_mcrA_copies",
            "strict_mcrA_copies",
        ]
    ]

    stars = pd.read_csv(
        star_members_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )[
        [
            "analysis_id",
            "cluster_id",
            "representative_analysis_id",
            "is_representative",
            "ANI_to_representative",
            "AF_to_representative",
        ]
    ].rename(
        columns={
            "cluster_id": "star_ANI99_AF50_cluster",
            "representative_analysis_id": (
                "provisional_star_representative"
            ),
            "is_representative": (
                "is_provisional_star_representative"
            ),
        }
    )

    abg_loci = pd.read_csv(
        abg_loci_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    abg_genome = (
        abg_loci.groupby("analysis_id")
        .agg(
            strict_McrABG_loci=(
                "locus_id",
                "size",
            ),
            exact_MCRII_split_loci=(
                "selected_split_class",
                lambda values: sum(
                    value
                    == "PROVISIONAL_MCRII_LIKE_EXACT_UNROOTED_SPLIT"
                    for value in values
                ),
            ),
            MCRI_like_loci=(
                "locus_type",
                lambda values: sum(
                    value == "MCRI_LIKE_BDCGA"
                    for value in values
                ),
            ),
            MCRII_architecture_loci=(
                "locus_type",
                lambda values: sum(
                    value
                    in {
                        "MCRII_LIKE_BDGA",
                        "MCRII_LIKE_BDGA_DG_FUSION",
                    }
                    for value in values
                ),
            ),
            McrABG_locus_anchor_discordances=(
                "locus_vs_nearest_anchor_discordance",
                lambda values: sum(
                    str(value).lower() == "true"
                    for value in values
                ),
            ),
        )
        .reset_index()
    )

    quality_keep = quality[
        [
            column
            for column in quality.columns
            if column not in {
                name_column,
                completeness_column,
                contamination_column,
            }
        ]
        + [
            name_column,
            completeness_column,
            contamination_column,
        ]
    ]

    master = (
        manifest.merge(
            quality_keep,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            assembly,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            status,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            copies,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            stars,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            abg_genome,
            on="analysis_id",
            how="left",
            validate="one_to_one",
        )
    )

    master[
        "checkm2_quality_tier"
    ] = master.apply(
        lambda row: quality_tier(
            float(row["checkm2_completeness"]),
            float(row["checkm2_contamination"]),
        ),
        axis=1,
    )
    master[
        "checkm2_quality_score"
    ] = (
        master["checkm2_completeness"]
        - 5.0
        * master["checkm2_contamination"]
    )
    master[
        "checkm2_completeness_bin"
    ] = master[
        "checkm2_completeness"
    ].map(completeness_bin)
    master[
        "has_any_mcrA"
    ] = pd.to_numeric(
        master["all_mcrA_copies"],
        errors="coerce",
    ).fillna(0) > 0
    master[
        "has_strict_mcrA"
    ] = pd.to_numeric(
        master["strict_mcrA_copies"],
        errors="coerce",
    ).fillna(0) > 0
    master[
        "has_strict_McrABG_locus"
    ] = pd.to_numeric(
        master["strict_McrABG_loci"],
        errors="coerce",
    ).fillna(0) > 0
    master[
        "has_exact_MCRII_split_locus"
    ] = pd.to_numeric(
        master["exact_MCRII_split_loci"],
        errors="coerce",
    ).fillna(0) > 0

    master.to_csv(
        out / "genome_quality_MCR_master_v01.tsv",
        sep="\t",
        index=False,
    )

    (
        master["checkm2_quality_tier"]
        .value_counts()
        .rename_axis("checkm2_quality_tier")
        .reset_index(name="genome_count")
        .to_csv(
            out / "quality_tier_counts_v01.tsv",
            sep="\t",
            index=False,
        )
    )

    (
        master.groupby(
            [
                "checkm2_quality_tier",
                "mcr_genome_status",
            ],
            dropna=False,
        )
        .size()
        .reset_index(name="genome_count")
        .to_csv(
            out / "mcr_status_by_quality_tier_v01.tsv",
            sep="\t",
            index=False,
        )
    )

    recovery = (
        master.groupby(
            "checkm2_completeness_bin",
            dropna=False,
        )
        .agg(
            genome_count=("analysis_id", "size"),
            median_completeness=(
                "checkm2_completeness",
                "median",
            ),
            median_contamination=(
                "checkm2_contamination",
                "median",
            ),
            genomes_with_any_mcrA=(
                "has_any_mcrA",
                "sum",
            ),
            genomes_with_strict_mcrA=(
                "has_strict_mcrA",
                "sum",
            ),
            genomes_with_strict_McrABG_locus=(
                "has_strict_McrABG_locus",
                "sum",
            ),
        )
        .reset_index()
    )
    recovery[
        "strict_mcrA_recovery_percent"
    ] = (
        100.0
        * recovery["genomes_with_strict_mcrA"]
        / recovery["genome_count"]
    )
    recovery[
        "strict_McrABG_recovery_percent"
    ] = (
        100.0
        * recovery[
            "genomes_with_strict_McrABG_locus"
        ]
        / recovery["genome_count"]
    )
    recovery.to_csv(
        out / "MCR_recovery_by_completeness_bin_v01.tsv",
        sep="\t",
        index=False,
    )

    no_mcr = master[
        master["mcr_genome_status"]
        == "NO_MCR_HIT"
    ].copy()
    no_mcr.to_csv(
        out / "NO_MCR_HIT_genomes_with_quality_v01.tsv",
        sep="\t",
        index=False,
    )

    summary = [
        ("genomes", len(master)),
        (
            "HQ_ANALYSIS_90_5",
            int(
                (
                    master[
                        "checkm2_quality_tier"
                    ]
                    == "HQ_ANALYSIS_90_5"
                ).sum()
            ),
        ),
        (
            "MQ_ANALYSIS_70_10",
            int(
                (
                    master[
                        "checkm2_quality_tier"
                    ]
                    == "MQ_ANALYSIS_70_10"
                ).sum()
            ),
        ),
        (
            "BELOW_MQ",
            int(
                (
                    master[
                        "checkm2_quality_tier"
                    ]
                    == "BELOW_MQ"
                ).sum()
            ),
        ),
        (
            "genomes_with_strict_mcrA",
            int(master["has_strict_mcrA"].sum()),
        ),
        (
            "genomes_with_strict_McrABG_locus",
            int(
                master[
                    "has_strict_McrABG_locus"
                ].sum()
            ),
        ),
        (
            "genomes_with_exact_MCRII_split_locus",
            int(
                master[
                    "has_exact_MCRII_split_locus"
                ].sum()
            ),
        ),
        (
            "NO_MCR_HIT_genomes",
            len(no_mcr),
        ),
        (
            "NO_MCR_HIT_HQ_or_MQ",
            int(
                no_mcr[
                    "checkm2_quality_tier"
                ].isin(
                    [
                        "HQ_ANALYSIS_90_5",
                        "MQ_ANALYSIS_70_10",
                    ]
                ).sum()
            ),
        ),
    ]

    with (
        out / "quality_MCR_QA_summary_v01.tsv"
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

    print("\nMCR recovery by completeness:")
    print(recovery.to_string(index=False))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
