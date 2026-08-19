#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import pandas as pd


TRUE_VALUES = {"true", "1", "yes", "y"}


def as_bool(value: object) -> bool:
    return str(value).strip().lower() in TRUE_VALUES


def as_float(value: object, default: float = 0.0) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def as_int(value: object, default: int = 0) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def quality_rank(row: pd.Series) -> tuple:
    tier_rank = {
        "HQ_ANALYSIS_90_5": 3,
        "MQ_ANALYSIS_70_10": 2,
        "BELOW_MQ": 1,
    }.get(str(row.get("checkm2_quality_tier", "")), 0)

    analysis_id = str(row["analysis_id"])

    return (
        tier_rank,
        as_float(row.get("checkm2_quality_score")),
        as_float(row.get("checkm2_completeness")),
        -as_float(row.get("checkm2_contamination")),
        1
        if str(row.get("source_group", ""))
        == "cultured_isolate_reference"
        else 0,
        1 if "GCA_" in analysis_id else 0,
        as_int(row.get("assembly_N50_bp")),
        -as_int(row.get("assembly_contigs")),
        as_int(row.get("assembly_total_bp")),
        analysis_id,
    )


def context_pool(
    group: pd.DataFrame,
) -> tuple[str, pd.DataFrame]:
    strict_abg = group[
        group["has_strict_McrABG_locus_bool"]
    ]
    if not strict_abg.empty:
        return "STRICT_MCRABG_CONTEXT", strict_abg

    strict_a = group[
        group["has_strict_mcrA_bool"]
    ]
    if not strict_a.empty:
        return "STRICT_MCRA_CONTEXT", strict_a

    any_a = group[
        group["has_any_mcrA_bool"]
    ]
    if not any_a.empty:
        return "FRAGMENTED_MCRA_CONTEXT", any_a

    subunits = group[
        group["mcr_genome_status"].eq(
            "OTHER_MCR_SUBUNITS_ONLY"
        )
    ]
    if not subunits.empty:
        return "OTHER_MCR_SUBUNITS_CONTEXT", subunits

    return "NO_MCR_SIGNAL_IN_CLUSTER", group


def safe_symlink(
    source: Path,
    destination: Path,
) -> None:
    if not source.is_file():
        raise FileNotFoundError(source)

    if destination.is_symlink():
        if destination.resolve() != source.resolve():
            raise RuntimeError(
                f"Conflicting symlink: {destination}"
            )
        return

    if destination.exists():
        raise RuntimeError(
            f"Non-symlink destination exists: {destination}"
        )

    destination.symlink_to(source.resolve())


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument(
        "--target-genus",
        default="Methanobrevibacter",
    )
    parser.add_argument(
        "--expected-target-genomes",
        type=int,
        default=447,
    )
    parser.add_argument(
        "--expected-target-clusters",
        type=int,
        default=146,
    )
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    gtdb_dir = (
        analysis
        / "08_quality_taxonomy"
        / "05_gtdb_integration_v03_authoritative"
    )

    all1119_path = (
        gtdb_dir
        / "all1119_quality_MCR_GTDB_with_cluster_inference_v03.tsv"
    )
    final398_path = (
        gtdb_dir
        / "final398_representatives_direct_authoritative_GTDB_v03.tsv"
    )
    members_path = (
        analysis
        / "08_quality_taxonomy"
        / "03_final_representatives"
        / "ANI99_AF50_final_cluster_members_v01.tsv"
    )

    required = [
        all1119_path,
        final398_path,
        members_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = analysis / "09_target_genus"
    table_dir = out / "01_curated_tables"
    genome_dir = out / "02_genome_sets"
    table_dir.mkdir(parents=True, exist_ok=True)
    genome_dir.mkdir(parents=True, exist_ok=True)

    all1119 = pd.read_csv(
        all1119_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    final398 = pd.read_csv(
        final398_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    members = pd.read_csv(
        members_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(all1119) != 1119:
        raise SystemExit(
            f"Expected 1119 genomes; observed {len(all1119)}"
        )
    if len(final398) != 398:
        raise SystemExit(
            f"Expected 398 representatives; observed {len(final398)}"
        )

    for column in (
        "has_any_mcrA",
        "has_strict_mcrA",
        "has_strict_McrABG_locus",
        "has_exact_MCRII_split_locus",
    ):
        all1119[f"{column}_bool"] = all1119[
            column
        ].map(as_bool)

    target = all1119[
        all1119["assigned_genus"].eq(
            args.target_genus
        )
    ].copy()

    target_reps = final398[
        final398["genus"].eq(
            args.target_genus
        )
    ].copy()

    target_clusters = set(
        target_reps["cluster_id"]
    )

    if len(target) != args.expected_target_genomes:
        raise SystemExit(
            f"Expected {args.expected_target_genomes} "
            f"{args.target_genus} genomes; observed {len(target)}"
        )

    if len(target_reps) != args.expected_target_clusters:
        raise SystemExit(
            f"Expected {args.expected_target_clusters} "
            f"{args.target_genus} ANI clusters; "
            f"observed {len(target_reps)}"
        )

    if set(target["cluster_id"]) != target_clusters:
        raise SystemExit(
            "Target genome clusters differ from target "
            "representative clusters"
        )

    genus_per_cluster = (
        all1119.groupby("cluster_id")[
            "assigned_genus"
        ]
        .nunique()
    )
    species_per_cluster = (
        all1119.groupby("cluster_id")[
            "assigned_species"
        ]
        .nunique()
    )

    genus_heterogeneous = genus_per_cluster[
        genus_per_cluster > 1
    ]
    species_heterogeneous = species_per_cluster[
        species_per_cluster > 1
    ]

    if not genus_heterogeneous.empty:
        raise SystemExit(
            "ANI99 clusters with multiple GTDB genera were found"
        )

    if not species_heterogeneous.empty:
        raise SystemExit(
            "ANI99 clusters with multiple GTDB species labels "
            "were found"
        )

    target = target.sort_values(
        ["cluster_id", "analysis_id"]
    )
    target_reps = target_reps.sort_values(
        ["species", "cluster_id"]
    )

    target_hqmq_reps = target_reps[
        target_reps[
            "checkm2_quality_tier"
        ].isin(
            [
                "HQ_ANALYSIS_90_5",
                "MQ_ANALYSIS_70_10",
            ]
        )
    ].copy()

    non_target_reps = final398[
        ~final398["genus"].eq(
            args.target_genus
        )
    ].copy()

    target.to_csv(
        table_dir
        / "Methanobrevibacter_all447_genomes_v01.tsv",
        sep="\t",
        index=False,
    )
    target_reps.to_csv(
        table_dir
        / "Methanobrevibacter_ANI99_AF50_146_representatives_v01.tsv",
        sep="\t",
        index=False,
    )
    target_hqmq_reps.to_csv(
        table_dir
        / "Methanobrevibacter_ANI99_AF50_HQMQ_representatives_v01.tsv",
        sep="\t",
        index=False,
    )
    non_target_reps.to_csv(
        table_dir
        / "non_target_252_representatives_v01.tsv",
        sep="\t",
        index=False,
    )

    target_members = members[
        members["cluster_id"].isin(
            target_clusters
        )
    ].merge(
        target,
        on="analysis_id",
        how="left",
        validate="one_to_one",
        suffixes=("_cluster", ""),
    )

    if len(target_members) != len(target):
        raise SystemExit(
            "Target cluster-member merge did not retain "
            "all target genomes"
        )

    cluster_rows = []
    context_rows = []

    rep_by_cluster = target_reps.set_index(
        "cluster_id"
    )

    for cluster_id, group in target_members.groupby(
        "cluster_id",
        sort=True,
    ):
        rep = rep_by_cluster.loc[cluster_id]
        genome_rep_id = rep[
            "final_representative_analysis_id"
        ]

        role, pool = context_pool(group)
        context = sorted(
            (
                row
                for _, row in pool.iterrows()
            ),
            key=quality_rank,
            reverse=True,
        )[0]

        context_id = context["analysis_id"]

        cluster_rows.append(
            {
                "cluster_id": cluster_id,
                "cluster_size": len(group),
                "GTDB_species": group[
                    "assigned_species"
                ].iloc[0],
                "genome_representative_analysis_id": (
                    genome_rep_id
                ),
                "genome_representative_quality_tier": (
                    rep["checkm2_quality_tier"]
                ),
                "genome_representative_mcr_status": (
                    rep["mcr_genome_status"]
                ),
                "MCR_context_role": role,
                "MCR_context_representative_analysis_id": (
                    context_id
                ),
                "MCR_context_equals_genome_representative": (
                    context_id == genome_rep_id
                ),
                "cluster_any_mcrA": bool(
                    group[
                        "has_any_mcrA_bool"
                    ].any()
                ),
                "cluster_any_strict_mcrA": bool(
                    group[
                        "has_strict_mcrA_bool"
                    ].any()
                ),
                "cluster_any_strict_McrABG": bool(
                    group[
                        "has_strict_McrABG_locus_bool"
                    ].any()
                ),
                "cluster_all_NO_MCR_HIT": bool(
                    group["mcr_genome_status"]
                    .eq("NO_MCR_HIT")
                    .all()
                ),
                "cluster_mcr_status_heterogeneous": (
                    group[
                        "mcr_genome_status"
                    ].nunique() > 1
                ),
                "genome_rep_misses_available_strict_mcrA": (
                    bool(
                        group[
                            "has_strict_mcrA_bool"
                        ].any()
                    )
                    and as_int(
                        rep["strict_mcrA_copies"]
                    ) == 0
                ),
                "genome_rep_misses_available_strict_McrABG": (
                    bool(
                        group[
                            "has_strict_McrABG_locus_bool"
                        ].any()
                    )
                    and as_int(
                        rep["strict_McrABG_loci"]
                    ) == 0
                ),
            }
        )

        context_rows.append(
            {
                "cluster_id": cluster_id,
                "analysis_id": context_id,
                "MCR_context_role": role,
                "GTDB_species": context[
                    "assigned_species"
                ],
                "quality_tier": context[
                    "checkm2_quality_tier"
                ],
                "completeness": context[
                    "checkm2_completeness"
                ],
                "contamination": context[
                    "checkm2_contamination"
                ],
                "mcr_genome_status": context[
                    "mcr_genome_status"
                ],
                "strict_mcrA_copies": context[
                    "strict_mcrA_copies"
                ],
                "strict_McrABG_loci": context[
                    "strict_McrABG_loci"
                ],
                "source_snapshot_fasta": context[
                    "source_snapshot_fasta"
                ],
            }
        )

    cluster_table = pd.DataFrame(
        cluster_rows
    )
    context_table = pd.DataFrame(
        context_rows
    )

    cluster_table.to_csv(
        table_dir
        / "Methanobrevibacter_146_cluster_MCR_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    context_table.to_csv(
        table_dir
        / "Methanobrevibacter_146_MCR_context_representatives_v01.tsv",
        sep="\t",
        index=False,
    )

    species_summary = (
        target_reps.assign(
            GTDB_species=target_reps[
                "species"
            ].replace("", "UNRESOLVED")
        )
        .groupby("GTDB_species")
        .agg(
            ANI99_clusters=("cluster_id", "size"),
            HQ_representatives=(
                "checkm2_quality_tier",
                lambda values: sum(
                    value == "HQ_ANALYSIS_90_5"
                    for value in values
                ),
            ),
            MQ_representatives=(
                "checkm2_quality_tier",
                lambda values: sum(
                    value == "MQ_ANALYSIS_70_10"
                    for value in values
                ),
            ),
            BELOW_MQ_representatives=(
                "checkm2_quality_tier",
                lambda values: sum(
                    value == "BELOW_MQ"
                    for value in values
                ),
            ),
            FULL_BDCGA=(
                "mcr_genome_status",
                lambda values: sum(
                    value == "FULL_BDCGA"
                    for value in values
                ),
            ),
            CORE_ABG=(
                "mcr_genome_status",
                lambda values: sum(
                    value == "CORE_ABG"
                    for value in values
                ),
            ),
            NO_MCR_HIT=(
                "mcr_genome_status",
                lambda values: sum(
                    value == "NO_MCR_HIT"
                    for value in values
                ),
            ),
        )
        .reset_index()
        .sort_values(
            "ANI99_clusters",
            ascending=False,
        )
    )
    species_summary.to_csv(
        table_dir
        / "Methanobrevibacter_GTDB_species_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    source_summary = (
        target.groupby(
            ["data_source", "source_group"],
            dropna=False,
        )
        .agg(
            genomes=("analysis_id", "size"),
            ANI99_clusters=("cluster_id", "nunique"),
            strict_mcrA_genomes=(
                "has_strict_mcrA_bool",
                "sum",
            ),
            strict_McrABG_genomes=(
                "has_strict_McrABG_locus_bool",
                "sum",
            ),
        )
        .reset_index()
        .sort_values(
            ["ANI99_clusters", "genomes"],
            ascending=False,
        )
    )
    source_summary.to_csv(
        table_dir
        / "Methanobrevibacter_source_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    all_genus_summary = (
        all1119.groupby("assigned_genus")
        .agg(
            genomes=("analysis_id", "size"),
            ANI99_clusters=("cluster_id", "nunique"),
            HQ_genomes=(
                "checkm2_quality_tier",
                lambda values: sum(
                    value == "HQ_ANALYSIS_90_5"
                    for value in values
                ),
            ),
            MQ_genomes=(
                "checkm2_quality_tier",
                lambda values: sum(
                    value == "MQ_ANALYSIS_70_10"
                    for value in values
                ),
            ),
            strict_mcrA_genomes=(
                "has_strict_mcrA_bool",
                "sum",
            ),
            strict_McrABG_genomes=(
                "has_strict_McrABG_locus_bool",
                "sum",
            ),
        )
        .reset_index()
        .sort_values(
            "ANI99_clusters",
            ascending=False,
        )
    )
    all_genus_summary.to_csv(
        table_dir
        / "all1119_GTDB_genus_composition_v01.tsv",
        sep="\t",
        index=False,
    )

    symlink_sets = {
        "Methanobrevibacter_all447": (
            target["analysis_id"].drop_duplicates().tolist()
        ),
        "Methanobrevibacter_ANI99_reps146": (
            target_reps[
                "final_representative_analysis_id"
            ].drop_duplicates().tolist()
        ),
        "Methanobrevibacter_ANI99_HQMQ_reps": (
            target_hqmq_reps[
                "final_representative_analysis_id"
            ].drop_duplicates().tolist()
        ),
        "Methanobrevibacter_MCR_context_reps": (
            context_table[
                "analysis_id"
            ].drop_duplicates().tolist()
        ),
    }

    source_map = target.set_index(
        "analysis_id"
    )["source_snapshot_fasta"].to_dict()

    for set_name, analysis_ids in symlink_sets.items():
        set_dir = genome_dir / set_name
        set_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        for analysis_id in analysis_ids:
            if analysis_id not in source_map:
                raise SystemExit(
                    f"Symlink-set analysis ID is not in the "
                    f"target genome table: {analysis_id}"
                )

            source = Path(
                source_map[analysis_id]
            ).expanduser()
            destination = (
                set_dir / f"{analysis_id}.fna"
            )
            safe_symlink(
                source=source,
                destination=destination,
            )

    optional_outputs = []

    optional_tables = [
        (
            analysis
            / "06_mcrabg_phylogeny"
            / "03_reference_annotation_v02_unrooted"
            / "McrABG_locus_unrooted_anchor_annotation_v02.tsv",
            "Methanobrevibacter_McrABG_loci_v01.tsv",
        ),
        (
            analysis
            / "06_mcra_phylogeny"
            / "04_reference_clade_annotation"
            / "mcrA_protein_reference_clade_annotation_v01.tsv",
            "Methanobrevibacter_McrA_proteins_v01.tsv",
        ),
    ]

    target_ids = set(target["analysis_id"])

    for source_path, output_name in optional_tables:
        if not source_path.is_file():
            continue

        table = pd.read_csv(
            source_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )

        if "analysis_id" not in table.columns:
            continue

        subset = table[
            table["analysis_id"].isin(
                target_ids
            )
        ].copy()
        subset.to_csv(
            table_dir / output_name,
            sep="\t",
            index=False,
        )
        optional_outputs.append(
            f"{output_name}:{len(subset)}"
        )

    metrics = [
        ("all_candidate_genomes", len(all1119)),
        ("all_candidate_ANI99_clusters", len(final398)),
        ("target_genus", args.target_genus),
        ("target_genomes", len(target)),
        ("target_ANI99_clusters", len(target_reps)),
        (
            "target_HQ_representatives",
            int(
                target_reps[
                    "checkm2_quality_tier"
                ].eq(
                    "HQ_ANALYSIS_90_5"
                ).sum()
            ),
        ),
        (
            "target_MQ_representatives",
            int(
                target_reps[
                    "checkm2_quality_tier"
                ].eq(
                    "MQ_ANALYSIS_70_10"
                ).sum()
            ),
        ),
        (
            "target_BELOW_MQ_representatives",
            int(
                target_reps[
                    "checkm2_quality_tier"
                ].eq(
                    "BELOW_MQ"
                ).sum()
            ),
        ),
        (
            "target_GTDB_species_labels_nonempty",
            int(
                target_reps["species"]
                .replace("", pd.NA)
                .nunique()
            ),
        ),
        (
            "target_unresolved_species_representatives",
            int(
                target_reps["species"]
                .eq("")
                .sum()
            ),
        ),
        (
            "target_clusters_with_any_mcrA",
            int(
                cluster_table[
                    "cluster_any_mcrA"
                ].sum()
            ),
        ),
        (
            "target_clusters_with_strict_mcrA",
            int(
                cluster_table[
                    "cluster_any_strict_mcrA"
                ].sum()
            ),
        ),
        (
            "target_clusters_with_strict_McrABG",
            int(
                cluster_table[
                    "cluster_any_strict_McrABG"
                ].sum()
            ),
        ),
        (
            "target_clusters_all_NO_MCR_HIT",
            int(
                cluster_table[
                    "cluster_all_NO_MCR_HIT"
                ].sum()
            ),
        ),
        (
            "target_clusters_MCR_status_heterogeneous",
            int(
                cluster_table[
                    "cluster_mcr_status_heterogeneous"
                ].sum()
            ),
        ),
        (
            "target_genome_reps_missing_available_strict_mcrA",
            int(
                cluster_table[
                    "genome_rep_misses_available_strict_mcrA"
                ].sum()
            ),
        ),
        (
            "target_genome_reps_missing_available_strict_McrABG",
            int(
                cluster_table[
                    "genome_rep_misses_available_strict_McrABG"
                ].sum()
            ),
        ),
        ("non_target_genomes", len(all1119) - len(target)),
        ("non_target_ANI99_clusters", len(non_target_reps)),
        (
            "genus_heterogeneous_ANI99_clusters",
            len(genus_heterogeneous),
        ),
        (
            "species_label_heterogeneous_ANI99_clusters",
            len(species_heterogeneous),
        ),
        (
            "optional_target_MCR_tables",
            ";".join(optional_outputs),
        ),
    ]

    with (
        table_dir / "target_genus_QA_summary_v01.tsv"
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
        writer.writerows(metrics)

    for key, value in metrics:
        print(f"{key}: {value}")

    print(
        "\n[DONE] Target-genus dataset was curated."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
