#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from Bio import SeqIO


EXPECTED = {
    "target_genomes": 447,
    "target_clusters": 146,
    "all447_HQ": 61,
    "all447_MQ": 202,
    "all447_BELOW_MQ": 184,
    "HQMQ_genomes": 263,
    "cluster_representatives": 146,
    "cluster_HQMQ_representatives": 78,
    "MCR_context_representatives": 146,
}

QUALITY_ORDER = [
    "HQ_ANALYSIS_90_5",
    "MQ_ANALYSIS_70_10",
    "BELOW_MQ",
]

COHORT_ORDER = [
    "R447_ALL_TARGET",
    "R263_HQMQ",
    "R146_CLUSTER_REP",
    "R78_CLUSTER_REP_HQMQ",
    "R146_MCR_CONTEXT_REP",
]

COHORT_DESCRIPTIONS = {
    "R447_ALL_TARGET": (
        "All 447 GTDB-confirmed Methanobrevibacter genomes; "
        "used once to define a shared orthogroup universe and "
        "for completeness-aware sensitivity analyses."
    ),
    "R263_HQMQ": (
        "All 263 HQ/MQ genomes; primary genome-level frequency "
        "and association cohort, with ANI-cluster and phylogeny "
        "controls required downstream."
    ),
    "R146_CLUSTER_REP": (
        "One best-quality genome representative per ANI99/AF50 "
        "cluster; primary cluster-balanced phylogenomic backbone."
    ),
    "R78_CLUSTER_REP_HQMQ": (
        "HQ/MQ subset of the 146 cluster representatives; strict "
        "core-genome and incompleteness sensitivity cohort."
    ),
    "R146_MCR_CONTEXT_REP": (
        "One MCR-context representative per ANI99/AF50 cluster; "
        "reserved for MCR-neighbourhood and MCR-linked mechanistic "
        "analyses, not for ordinary pangenome frequency estimates."
    ),
}


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def atomic_link(
    source: Path,
    destination: Path,
    mode: str,
) -> None:
    destination.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if mode == "manifest-only":
        return

    if destination.is_symlink():
        if destination.resolve() == source.resolve():
            return
        destination.unlink()

    elif destination.exists():
        if mode == "copy":
            return
        raise RuntimeError(
            f"Destination exists and is not the expected symlink: "
            f"{destination}"
        )

    temporary = destination.with_name(
        destination.name
        + ".tmp"
    )

    if temporary.exists() or temporary.is_symlink():
        temporary.unlink()

    if mode == "symlink":
        os.symlink(
            source.resolve(),
            temporary,
        )
    elif mode == "copy":
        shutil.copy2(
            source,
            temporary,
        )
    else:
        raise ValueError(
            f"Unsupported link mode: {mode}"
        )

    temporary.replace(
        destination
    )


def count_fasta(
    path: Path,
) -> tuple[int, int, int, int, int]:
    count = 0
    duplicate_ids = 0
    short_lt_50 = 0
    invalid_amino_acids = 0
    total_length = 0
    seen: set[str] = set()
    allowed = set(
        "ACDEFGHIKLMNPQRSTVWYBXZJUO*-"
    )

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for record in SeqIO.parse(
            handle,
            "fasta",
        ):
            count += 1
            identifier = record.id

            if identifier in seen:
                duplicate_ids += 1
            else:
                seen.add(
                    identifier
                )

            sequence = str(
                record.seq
            ).upper()
            length = len(sequence)
            total_length += length

            if length < 50:
                short_lt_50 += 1

            if set(sequence) - allowed:
                invalid_amino_acids += 1

    return (
        count,
        duplicate_ids,
        short_lt_50,
        invalid_amino_acids,
        total_length,
    )


def count_nucleotide_fasta(
    path: Path,
) -> tuple[int, int]:
    count = 0
    duplicate_ids = 0
    seen: set[str] = set()

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for record in SeqIO.parse(
            handle,
            "fasta",
        ):
            count += 1

            if record.id in seen:
                duplicate_ids += 1
            else:
                seen.add(
                    record.id
                )

    return count, duplicate_ids


def count_gff_cds(
    path: Path,
) -> int:
    count = 0

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if (
                not line
                or line.startswith("#")
            ):
                continue

            fields = line.rstrip(
                "\n"
            ).split("\t")

            if len(fields) >= 3 and fields[2] == "CDS":
                count += 1

    return count


def audit_one(
    row: dict[str, object],
) -> dict[str, object]:
    analysis_id = str(
        row["analysis_id"]
    )
    faa = Path(
        str(row["prodigal_faa"])
    )
    genes = Path(
        str(row["prodigal_genes_fna"])
    )
    gff = Path(
        str(row["prodigal_gff"])
    )
    genome = Path(
        str(row["preferred_genome_fasta"])
    )

    for path in (
        faa,
        genes,
        gff,
        genome,
    ):
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(
                f"Missing or empty input for {analysis_id}: {path}"
            )

    (
        proteins,
        duplicate_protein_ids,
        proteins_lt50,
        invalid_protein_sequences,
        total_protein_aa,
    ) = count_fasta(
        faa
    )

    (
        gene_sequences,
        duplicate_gene_ids,
    ) = count_nucleotide_fasta(
        genes
    )

    gff_cds = count_gff_cds(
        gff
    )

    return {
        "analysis_id": analysis_id,
        "cluster_id": row["cluster_id"],
        "checkm2_quality_tier": (
            row["checkm2_quality_tier"]
        ),
        "checkm2_completeness": (
            row["checkm2_completeness"]
        ),
        "checkm2_contamination": (
            row["checkm2_contamination"]
        ),
        "faa_size_bytes": (
            faa.stat().st_size
        ),
        "genes_fna_size_bytes": (
            genes.stat().st_size
        ),
        "gff_size_bytes": (
            gff.stat().st_size
        ),
        "genome_fasta_size_bytes": (
            genome.stat().st_size
        ),
        "protein_count": proteins,
        "gene_sequence_count": (
            gene_sequences
        ),
        "gff_CDS_count": gff_cds,
        "protein_gene_count_match": (
            proteins == gene_sequences
        ),
        "protein_gff_count_match": (
            proteins == gff_cds
        ),
        "duplicate_protein_ids_within_genome": (
            duplicate_protein_ids
        ),
        "duplicate_gene_ids_within_genome": (
            duplicate_gene_ids
        ),
        "proteins_lt50aa": proteins_lt50,
        "invalid_protein_sequences": (
            invalid_protein_sequences
        ),
        "total_protein_aa": (
            total_protein_aa
        ),
    }


def write_metric_table(
    path: Path,
    rows: list[tuple[str, object]],
) -> None:
    with path.open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(
            [
                "metric",
                "value",
            ]
        )
        writer.writerows(
            rows
        )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
    )
    parser.add_argument(
        "--link-mode",
        choices=[
            "symlink",
            "copy",
            "manifest-only",
        ],
        default="symlink",
    )
    parser.add_argument(
        "--skip-sequence-audit",
        action="store_true",
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    authoritative_path = (
        analysis
        / "08_quality_taxonomy"
        / "05_gtdb_integration_v03_authoritative"
        / "all1119_quality_MCR_GTDB_with_cluster_inference_v03.tsv"
    )
    cluster_state_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    )
    prodigal_root = (
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "01_prodigal"
    )

    for path in (
        authoritative_path,
        cluster_state_path,
        prodigal_root,
    ):
        if not path.exists():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    authoritative = pd.read_csv(
        authoritative_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    clusters = pd.read_csv(
        cluster_state_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    required_authoritative = {
        "analysis_id",
        "analysis_symlink_fasta",
        "source_snapshot_fasta",
        "data_source",
        "source_group",
        "genome_id",
        "checkm2_completeness",
        "checkm2_contamination",
        "checkm2_quality_tier",
        "checkm2_quality_score",
        "assembly_total_bp",
        "assembly_contigs",
        "assembly_N50_bp",
        "mcr_genome_status",
        "strict_mcrA_copies",
        "strict_McrABG_loci",
        "cluster_id",
        "assigned_genus",
        "assigned_species",
    }
    required_clusters = {
        "cluster_id",
        "cluster_size",
        "GTDB_species",
        "genome_representative_analysis_id",
        "genome_representative_quality_tier",
        "MCR_context_representative_analysis_id",
        "MCR_context_equals_genome_representative",
        "MCR_state_v01",
        "has_MCRI_like_McrA",
        "has_MCRII_MrtA_like_McrA",
        "has_unresolved_McrA",
        "has_strict_McrABG_locus",
        "has_mcrDG_fusion",
        "primary_MCRI_McrA_haplotype",
        "primary_MCRII_McrA_haplotype",
    }

    missing = (
        required_authoritative
        - set(
            authoritative.columns
        )
    )

    if missing:
        raise SystemExit(
            "Authoritative table missing columns: "
            + ", ".join(
                sorted(
                    missing
                )
            )
        )

    missing = (
        required_clusters
        - set(
            clusters.columns
        )
    )

    if missing:
        raise SystemExit(
            "Cluster-state table missing columns: "
            + ", ".join(
                sorted(
                    missing
                )
            )
        )

    target = authoritative[
        authoritative[
            "assigned_genus"
        ].eq(
            "Methanobrevibacter"
        )
    ].copy()

    if len(target) != EXPECTED[
        "target_genomes"
    ]:
        raise SystemExit(
            f"Expected {EXPECTED['target_genomes']} "
            f"target genomes; observed {len(target)}"
        )

    if target[
        "analysis_id"
    ].duplicated().any():
        raise SystemExit(
            "Target analysis IDs are not unique"
        )

    if target[
        "cluster_id"
    ].eq("").any():
        raise SystemExit(
            "Some target genomes lack an ANI cluster"
        )

    if target[
        "cluster_id"
    ].nunique() != EXPECTED[
        "target_clusters"
    ]:
        raise SystemExit(
            "Unexpected target ANI-cluster count"
        )

    if len(clusters) != EXPECTED[
        "target_clusters"
    ]:
        raise SystemExit(
            "Unexpected cluster-state row count"
        )

    if clusters[
        "cluster_id"
    ].duplicated().any():
        raise SystemExit(
            "Cluster-state table contains duplicate clusters"
        )

    target_ids = set(
        target[
            "analysis_id"
        ]
    )

    genome_reps = set(
        clusters[
            "genome_representative_analysis_id"
        ]
    )
    context_reps = set(
        clusters[
            "MCR_context_representative_analysis_id"
        ]
    )

    if not genome_reps <= target_ids:
        raise SystemExit(
            "Some genome representatives are outside "
            "the target genus set"
        )

    if not context_reps <= target_ids:
        raise SystemExit(
            "Some MCR-context representatives are outside "
            "the target genus set"
        )

    if len(genome_reps) != EXPECTED[
        "cluster_representatives"
    ]:
        raise SystemExit(
            "Genome representatives are not one-to-one "
            "with clusters"
        )

    if len(context_reps) != EXPECTED[
        "MCR_context_representatives"
    ]:
        raise SystemExit(
            "MCR-context representatives are not one-to-one "
            "with clusters"
        )

    cluster_annotation = clusters.set_index(
        "cluster_id"
    )

    for column in (
        "cluster_size",
        "GTDB_species",
        "MCR_state_v01",
        "genome_representative_analysis_id",
        "genome_representative_quality_tier",
        "MCR_context_representative_analysis_id",
        "MCR_context_equals_genome_representative",
        "has_MCRI_like_McrA",
        "has_MCRII_MrtA_like_McrA",
        "has_unresolved_McrA",
        "has_strict_McrABG_locus",
        "has_mcrDG_fusion",
        "primary_MCRI_McrA_haplotype",
        "primary_MCRII_McrA_haplotype",
    ):
        target[
            column
        ] = target[
            "cluster_id"
        ].map(
            cluster_annotation[
                column
            ]
        )

    if target[
        "MCR_state_v01"
    ].isna().any():
        raise SystemExit(
            "Some target genomes could not be mapped "
            "to cluster-level MCR states"
        )

    target[
        "is_HQ"
    ] = target[
        "checkm2_quality_tier"
    ].eq(
        "HQ_ANALYSIS_90_5"
    )
    target[
        "is_MQ"
    ] = target[
        "checkm2_quality_tier"
    ].eq(
        "MQ_ANALYSIS_70_10"
    )
    target[
        "is_HQMQ"
    ] = (
        target[
            "is_HQ"
        ]
        | target[
            "is_MQ"
        ]
    )
    target[
        "is_genome_representative"
    ] = target[
        "analysis_id"
    ].isin(
        genome_reps
    )
    target[
        "is_MCR_context_representative"
    ] = target[
        "analysis_id"
    ].isin(
        context_reps
    )

    target[
        "prodigal_faa"
    ] = target[
        "analysis_id"
    ].map(
        lambda identifier: str(
            prodigal_root
            / f"{identifier}.faa"
        )
    )
    target[
        "prodigal_genes_fna"
    ] = target[
        "analysis_id"
    ].map(
        lambda identifier: str(
            prodigal_root
            / f"{identifier}.genes.fna"
        )
    )
    target[
        "prodigal_gff"
    ] = target[
        "analysis_id"
    ].map(
        lambda identifier: str(
            prodigal_root
            / f"{identifier}.gff"
        )
    )

    preferred_genomes = []

    for _, row in target.iterrows():
        analysis_link = Path(
            row[
                "analysis_symlink_fasta"
            ]
        )
        source_fasta = Path(
            row[
                "source_snapshot_fasta"
            ]
        )

        if analysis_link.is_file():
            preferred = analysis_link
        elif source_fasta.is_file():
            preferred = source_fasta
        else:
            preferred = analysis_link

        preferred_genomes.append(
            str(
                preferred
            )
        )

    target[
        "preferred_genome_fasta"
    ] = preferred_genomes

    cohort_members: dict[
        str,
        set[str],
    ] = {
        "R447_ALL_TARGET": set(
            target[
                "analysis_id"
            ]
        ),
        "R263_HQMQ": set(
            target.loc[
                target[
                    "is_HQMQ"
                ],
                "analysis_id",
            ]
        ),
        "R146_CLUSTER_REP": (
            genome_reps
        ),
        "R78_CLUSTER_REP_HQMQ": set(
            target.loc[
                (
                    target[
                        "is_genome_representative"
                    ]
                    & target[
                        "is_HQMQ"
                    ]
                ),
                "analysis_id",
            ]
        ),
        "R146_MCR_CONTEXT_REP": (
            context_reps
        ),
    }

    expected_cohort_counts = {
        "R447_ALL_TARGET": (
            EXPECTED[
                "target_genomes"
            ]
        ),
        "R263_HQMQ": (
            EXPECTED[
                "HQMQ_genomes"
            ]
        ),
        "R146_CLUSTER_REP": (
            EXPECTED[
                "cluster_representatives"
            ]
        ),
        "R78_CLUSTER_REP_HQMQ": (
            EXPECTED[
                "cluster_HQMQ_representatives"
            ]
        ),
        "R146_MCR_CONTEXT_REP": (
            EXPECTED[
                "MCR_context_representatives"
            ]
        ),
    }

    for cohort, members in cohort_members.items():
        observed = len(
            members
        )
        expected = expected_cohort_counts[
            cohort
        ]

        if observed != expected:
            raise SystemExit(
                f"{cohort}: expected {expected}, "
                f"observed {observed}"
            )

    output_root = (
        analysis
        / "20_rumen_pangenome"
    )
    manifest_dir = (
        output_root
        / "00_manifest"
    )
    cohort_root = (
        output_root
        / "01_cohorts"
    )
    audit_dir = (
        output_root
        / "02_audit"
    )

    for directory in (
        manifest_dir,
        cohort_root,
        audit_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    membership = target[
        [
            "analysis_id",
            "cluster_id",
        ]
    ].copy()

    for cohort in COHORT_ORDER:
        membership[
            cohort
        ] = membership[
            "analysis_id"
        ].isin(
            cohort_members[
                cohort
            ]
        )

    membership.to_csv(
        manifest_dir
        / "cohort_membership_matrix_v01.tsv",
        sep="\t",
        index=False,
    )

    target.sort_values(
        [
            "cluster_id",
            "analysis_id",
        ]
    ).to_csv(
        manifest_dir
        / "rumen447_master_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    registry_rows = []

    for order, cohort in enumerate(
        COHORT_ORDER,
        start=1,
    ):
        subset = target[
            target[
                "analysis_id"
            ].isin(
                cohort_members[
                    cohort
                ]
            )
        ].copy().sort_values(
            [
                "cluster_id",
                "analysis_id",
            ]
        )

        cohort_dir = (
            cohort_root
            / cohort
        )

        for subdirectory in (
            "proteomes",
            "genes",
            "gff",
            "genomes",
        ):
            (
                cohort_dir
                / subdirectory
            ).mkdir(
                parents=True,
                exist_ok=True,
            )

        subset[
            "cohort_proteome_path"
        ] = subset[
            "analysis_id"
        ].map(
            lambda identifier: str(
                cohort_dir
                / "proteomes"
                / f"{identifier}.faa"
            )
        )
        subset[
            "cohort_genes_path"
        ] = subset[
            "analysis_id"
        ].map(
            lambda identifier: str(
                cohort_dir
                / "genes"
                / f"{identifier}.genes.fna"
            )
        )
        subset[
            "cohort_gff_path"
        ] = subset[
            "analysis_id"
        ].map(
            lambda identifier: str(
                cohort_dir
                / "gff"
                / f"{identifier}.gff"
            )
        )
        subset[
            "cohort_genome_path"
        ] = subset[
            "analysis_id"
        ].map(
            lambda identifier: str(
                cohort_dir
                / "genomes"
                / f"{identifier}.fna"
            )
        )

        for _, row in subset.iterrows():
            atomic_link(
                Path(
                    row[
                        "prodigal_faa"
                    ]
                ),
                Path(
                    row[
                        "cohort_proteome_path"
                    ]
                ),
                args.link_mode,
            )
            atomic_link(
                Path(
                    row[
                        "prodigal_genes_fna"
                    ]
                ),
                Path(
                    row[
                        "cohort_genes_path"
                    ]
                ),
                args.link_mode,
            )
            atomic_link(
                Path(
                    row[
                        "prodigal_gff"
                    ]
                ),
                Path(
                    row[
                        "cohort_gff_path"
                    ]
                ),
                args.link_mode,
            )
            atomic_link(
                Path(
                    row[
                        "preferred_genome_fasta"
                    ]
                ),
                Path(
                    row[
                        "cohort_genome_path"
                    ]
                ),
                args.link_mode,
            )

        manifest_path = (
            manifest_dir
            / f"{cohort}_manifest_v01.tsv"
        )
        subset.to_csv(
            manifest_path,
            sep="\t",
            index=False,
        )

        file_list_path = (
            manifest_dir
            / f"{cohort}_proteome_file_list_v01.txt"
        )
        file_list_path.write_text(
            "\n".join(
                subset[
                    "cohort_proteome_path"
                ]
            )
            + "\n",
            encoding="utf-8",
        )

        registry_rows.append(
            {
                "cohort_order": order,
                "cohort_id": cohort,
                "genome_count": len(
                    subset
                ),
                "ANI99_cluster_count": (
                    subset[
                        "cluster_id"
                    ].nunique()
                ),
                "HQ_genomes": int(
                    subset[
                        "is_HQ"
                    ].sum()
                ),
                "MQ_genomes": int(
                    subset[
                        "is_MQ"
                    ].sum()
                ),
                "BELOW_MQ_genomes": int(
                    (
                        ~subset[
                            "is_HQMQ"
                        ]
                    ).sum()
                ),
                "description": (
                    COHORT_DESCRIPTIONS[
                        cohort
                    ]
                ),
                "manifest_path": str(
                    manifest_path
                ),
                "proteome_directory": str(
                    cohort_dir
                    / "proteomes"
                ),
            }
        )

    registry = pd.DataFrame(
        registry_rows
    )
    registry.to_csv(
        manifest_dir
        / "pangenome_cohort_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    design_text = """# Rumen Methanobrevibacter pangenome design v01

## One orthogroup universe

Infer orthogroups once from `R447_ALL_TARGET`. Do not run
independent orthogroup clustering for each cohort, because that
would generate incompatible orthogroup identifiers.

## Cohort roles

- `R447_ALL_TARGET`: shared orthogroup universe and sensitivity.
- `R263_HQMQ`: primary genome-level frequency and association.
- `R146_CLUSTER_REP`: cluster-balanced phylogenomic backbone.
- `R78_CLUSTER_REP_HQMQ`: strict-core sensitivity analysis.
- `R146_MCR_CONTEXT_REP`: MCR-neighbourhood analysis only.

## Core definitions to use later

Do not define the core genome from raw presence in all 447 MAGs.
Later analyses should report at least:

1. HQ/MQ soft core, present in >=95% of R263 genomes.
2. Cluster core, present in >=95% of R146 ANI clusters after
   collapsing all members of each cluster.
3. Strict-quality representative sensitivity core, present in
   >=95% of R78 representatives.
4. Completeness-adjusted posterior core, estimated using genome
   completeness as the observation probability.

## Association models

MCR-state associations must control for:

- ANI cluster or species lineage;
- species-tree relatedness;
- genome completeness and contamination;
- source catalogue;
- uneven numbers of genomes per cluster.

The MCR-context representative cohort is not an independent
frequency cohort and must not be mixed with the genome
representative cohort in ordinary pangenome prevalence plots.
"""

    (
        manifest_dir
        / "pangenome_analysis_design_v01.md"
    ).write_text(
        design_text,
        encoding="utf-8",
    )

    if args.skip_sequence_audit:
        audit = target[
            [
                "analysis_id",
                "cluster_id",
                "checkm2_quality_tier",
                "checkm2_completeness",
                "checkm2_contamination",
            ]
        ].copy()
        audit[
            "sequence_audit_skipped"
        ] = True

    else:
        records = target.to_dict(
            orient="records"
        )

        with ThreadPoolExecutor(
            max_workers=max(
                1,
                args.threads,
            )
        ) as executor:
            audit_rows = list(
                executor.map(
                    audit_one,
                    records,
                )
            )

        audit = pd.DataFrame(
            audit_rows
        ).sort_values(
            [
                "cluster_id",
                "analysis_id",
            ]
        )

        audit.to_csv(
            audit_dir
            / "per_genome_input_audit_v01.tsv",
            sep="\t",
            index=False,
        )

        duplicate_global = 0
        seen_global: set[str] = set()
        duplicate_examples: list[
            dict[str, str]
        ] = []

        for _, row in target.sort_values(
            "analysis_id"
        ).iterrows():
            faa = Path(
                row[
                    "prodigal_faa"
                ]
            )

            with faa.open(
                "r",
                encoding="utf-8",
                errors="replace",
            ) as handle:
                for record in SeqIO.parse(
                    handle,
                    "fasta",
                ):
                    if record.id in seen_global:
                        duplicate_global += 1

                        if len(
                            duplicate_examples
                        ) < 100:
                            duplicate_examples.append(
                                {
                                    "protein_id": (
                                        record.id
                                    ),
                                    "analysis_id": (
                                        row[
                                            "analysis_id"
                                        ]
                                    ),
                                }
                            )
                    else:
                        seen_global.add(
                            record.id
                        )

        pd.DataFrame(
            duplicate_examples,
            columns=[
                "protein_id",
                "analysis_id",
            ],
        ).to_csv(
            audit_dir
            / "global_duplicate_protein_id_examples_v01.tsv",
            sep="\t",
            index=False,
        )

    quality_tables = []

    for cohort in COHORT_ORDER:
        subset = target[
            target[
                "analysis_id"
            ].isin(
                cohort_members[
                    cohort
                ]
            )
        ]

        counts = (
            subset[
                "checkm2_quality_tier"
            ]
            .value_counts()
            .reindex(
                QUALITY_ORDER,
                fill_value=0,
            )
        )

        for quality, count in counts.items():
            quality_tables.append(
                {
                    "cohort_id": cohort,
                    "quality_tier": quality,
                    "genome_count": int(
                        count
                    ),
                }
            )

    pd.DataFrame(
        quality_tables
    ).to_csv(
        audit_dir
        / "quality_counts_by_cohort_v01.tsv",
        sep="\t",
        index=False,
    )

    mcr_tables = []

    for cohort in COHORT_ORDER:
        subset = target[
            target[
                "analysis_id"
            ].isin(
                cohort_members[
                    cohort
                ]
            )
        ]

        counts = subset[
            "MCR_state_v01"
        ].value_counts()

        for state, count in counts.items():
            mcr_tables.append(
                {
                    "cohort_id": cohort,
                    "MCR_state_v01": state,
                    "genome_count": int(
                        count
                    ),
                    "ANI99_cluster_count": int(
                        subset.loc[
                            subset[
                                "MCR_state_v01"
                            ].eq(
                                state
                            ),
                            "cluster_id",
                        ].nunique()
                    ),
                }
            )

    pd.DataFrame(
        mcr_tables
    ).to_csv(
        audit_dir
        / "MCR_state_counts_by_cohort_v01.tsv",
        sep="\t",
        index=False,
    )

    species_tables = []

    for cohort in COHORT_ORDER:
        subset = target[
            target[
                "analysis_id"
            ].isin(
                cohort_members[
                    cohort
                ]
            )
        ].copy()

        subset[
            "assigned_species_display"
        ] = subset[
            "assigned_species"
        ].replace(
            "",
            "Unclassified Methanobrevibacter",
        )

        counts = subset[
            "assigned_species_display"
        ].value_counts()

        for species, count in counts.items():
            species_tables.append(
                {
                    "cohort_id": cohort,
                    "assigned_species": species,
                    "genome_count": int(
                        count
                    ),
                    "ANI99_cluster_count": int(
                        subset.loc[
                            subset[
                                "assigned_species_display"
                            ].eq(
                                species
                            ),
                            "cluster_id",
                        ].nunique()
                    ),
                }
            )

    pd.DataFrame(
        species_tables
    ).to_csv(
        audit_dir
        / "GTDB_species_counts_by_cohort_v01.tsv",
        sep="\t",
        index=False,
    )

    all_quality = target[
        "checkm2_quality_tier"
    ].value_counts()

    qa_rows: list[
        tuple[str, object]
    ] = [
        (
            "authoritative_rows",
            len(
                authoritative
            ),
        ),
        (
            "target_genomes",
            len(
                target
            ),
        ),
        (
            "target_ANI99_clusters",
            target[
                "cluster_id"
            ].nunique(),
        ),
        (
            "target_HQ_genomes",
            int(
                all_quality.get(
                    "HQ_ANALYSIS_90_5",
                    0,
                )
            ),
        ),
        (
            "target_MQ_genomes",
            int(
                all_quality.get(
                    "MQ_ANALYSIS_70_10",
                    0,
                )
            ),
        ),
        (
            "target_BELOW_MQ_genomes",
            int(
                all_quality.get(
                    "BELOW_MQ",
                    0,
                )
            ),
        ),
        (
            "R447_ALL_TARGET_genomes",
            len(
                cohort_members[
                    "R447_ALL_TARGET"
                ]
            ),
        ),
        (
            "R263_HQMQ_genomes",
            len(
                cohort_members[
                    "R263_HQMQ"
                ]
            ),
        ),
        (
            "R146_CLUSTER_REP_genomes",
            len(
                cohort_members[
                    "R146_CLUSTER_REP"
                ]
            ),
        ),
        (
            "R78_CLUSTER_REP_HQMQ_genomes",
            len(
                cohort_members[
                    "R78_CLUSTER_REP_HQMQ"
                ]
            ),
        ),
        (
            "R146_MCR_CONTEXT_REP_genomes",
            len(
                cohort_members[
                    "R146_MCR_CONTEXT_REP"
                ]
            ),
        ),
        (
            "genome_rep_context_rep_identical_clusters",
            int(
                clusters[
                    "MCR_context_equals_genome_representative"
                ].map(
                    bool_value
                ).sum()
            ),
        ),
        (
            "genome_rep_context_rep_different_clusters",
            int(
                (
                    ~clusters[
                        "MCR_context_equals_genome_representative"
                    ].map(
                        bool_value
                    )
                ).sum()
            ),
        ),
        (
            "link_mode",
            args.link_mode,
        ),
        (
            "sequence_audit_skipped",
            args.skip_sequence_audit,
        ),
    ]

    if not args.skip_sequence_audit:
        qa_rows.extend(
            [
                (
                    "audited_genomes",
                    len(
                        audit
                    ),
                ),
                (
                    "total_target_proteins",
                    int(
                        audit[
                            "protein_count"
                        ].sum()
                    ),
                ),
                (
                    "genomes_with_protein_gene_count_mismatch",
                    int(
                        (
                            ~audit[
                                "protein_gene_count_match"
                            ]
                        ).sum()
                    ),
                ),
                (
                    "genomes_with_protein_gff_count_mismatch",
                    int(
                        (
                            ~audit[
                                "protein_gff_count_match"
                            ]
                        ).sum()
                    ),
                ),
                (
                    "within_genome_duplicate_protein_ids",
                    int(
                        audit[
                            "duplicate_protein_ids_within_genome"
                        ].sum()
                    ),
                ),
                (
                    "within_genome_duplicate_gene_ids",
                    int(
                        audit[
                            "duplicate_gene_ids_within_genome"
                        ].sum()
                    ),
                ),
                (
                    "global_duplicate_protein_ids",
                    duplicate_global,
                ),
                (
                    "invalid_protein_sequences",
                    int(
                        audit[
                            "invalid_protein_sequences"
                        ].sum()
                    ),
                ),
                (
                    "proteins_lt50aa",
                    int(
                        audit[
                            "proteins_lt50aa"
                        ].sum()
                    ),
                ),
            ]
        )

    write_metric_table(
        audit_dir
        / "phase10a_rumen_pangenome_input_QA_v01.tsv",
        qa_rows,
    )

    expected_checks = {
        "target_genomes": (
            len(
                target
            )
            == EXPECTED[
                "target_genomes"
            ]
        ),
        "target_clusters": (
            target[
                "cluster_id"
            ].nunique()
            == EXPECTED[
                "target_clusters"
            ]
        ),
        "all447_HQ": (
            int(
                all_quality.get(
                    "HQ_ANALYSIS_90_5",
                    0,
                )
            )
            == EXPECTED[
                "all447_HQ"
            ]
        ),
        "all447_MQ": (
            int(
                all_quality.get(
                    "MQ_ANALYSIS_70_10",
                    0,
                )
            )
            == EXPECTED[
                "all447_MQ"
            ]
        ),
        "all447_BELOW_MQ": (
            int(
                all_quality.get(
                    "BELOW_MQ",
                    0,
                )
            )
            == EXPECTED[
                "all447_BELOW_MQ"
            ]
        ),
        "R263_HQMQ": (
            len(
                cohort_members[
                    "R263_HQMQ"
                ]
            )
            == EXPECTED[
                "HQMQ_genomes"
            ]
        ),
        "R146_CLUSTER_REP": (
            len(
                cohort_members[
                    "R146_CLUSTER_REP"
                ]
            )
            == EXPECTED[
                "cluster_representatives"
            ]
        ),
        "R78_CLUSTER_REP_HQMQ": (
            len(
                cohort_members[
                    "R78_CLUSTER_REP_HQMQ"
                ]
            )
            == EXPECTED[
                "cluster_HQMQ_representatives"
            ]
        ),
        "R146_MCR_CONTEXT_REP": (
            len(
                cohort_members[
                    "R146_MCR_CONTEXT_REP"
                ]
            )
            == EXPECTED[
                "MCR_context_representatives"
            ]
        ),
    }

    if not args.skip_sequence_audit:
        expected_checks.update(
            {
                "all_input_files_valid": (
                    len(
                        audit
                    )
                    == EXPECTED[
                        "target_genomes"
                    ]
                ),
                "protein_gene_counts_match": (
                    audit[
                        "protein_gene_count_match"
                    ].all()
                ),
                "protein_gff_counts_match": (
                    audit[
                        "protein_gff_count_match"
                    ].all()
                ),
                "within_genome_protein_IDs_unique": (
                    audit[
                        "duplicate_protein_ids_within_genome"
                    ].sum()
                    == 0
                ),
                "global_protein_IDs_unique": (
                    duplicate_global
                    == 0
                ),
                "protein_sequences_valid": (
                    audit[
                        "invalid_protein_sequences"
                    ].sum()
                    == 0
                ),
            }
        )

    check_table = pd.DataFrame(
        [
            {
                "check": check,
                "passed": bool(
                    passed
                ),
            }
            for check, passed
            in expected_checks.items()
        ]
    )
    check_table.to_csv(
        audit_dir
        / "phase10a_expected_checks_v01.tsv",
        sep="\t",
        index=False,
    )

    if not check_table[
        "passed"
    ].all():
        failed = check_table.loc[
            ~check_table[
                "passed"
            ],
            "check",
        ].tolist()

        raise SystemExit(
            "Phase 10A checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "\nCohort registry:"
    )
    print(
        registry[
            [
                "cohort_id",
                "genome_count",
                "ANI99_cluster_count",
                "HQ_genomes",
                "MQ_genomes",
                "BELOW_MQ_genomes",
            ]
        ].to_string(
            index=False
        )
    )

    print(
        "\nPhase 10A QA:"
    )

    for metric, value in qa_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Rumen Methanobrevibacter "
        "pangenome cohorts were frozen and audited."
    )
    print(
        "[NEXT] Define one orthogroup universe from "
        "R447_ALL_TARGET after reviewing this QA."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
