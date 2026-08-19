#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import math
import shutil
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd


EXPECTED_GENOMES = 447
EXPECTED_PROTEINS = 701799

COHORTS = [
    "R447_ALL_TARGET",
    "R263_HQMQ",
    "R146_CLUSTER_REP",
    "R78_CLUSTER_REP_HQMQ",
    "R146_MCR_CONTEXT_REP",
]


def normalize_species_column(
    value: str,
) -> str:
    name = str(
        value
    ).strip()

    for suffix in (
        ".faa",
        ".fa",
        ".fasta",
        ".pep",
    ):
        if name.endswith(
            suffix
        ):
            name = name[
                : -len(
                    suffix
                )
            ]
            break

    return name


def split_genes(
    value: object,
) -> list[str]:
    text = str(
        value
    ).strip()

    if (
        not text
        or text.lower() == "nan"
    ):
        return []

    return [
        gene.strip()
        for gene in text.split(
            ","
        )
        if gene.strip()
    ]


def load_membership_table(
    path: Path,
    expected_species: set[str],
) -> tuple[
    pd.DataFrame,
    dict[str, str],
]:
    table = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if table.empty:
        return table, {}

    first = table.columns[0]
    rename = {}

    for column in table.columns[1:]:
        normalized = normalize_species_column(
            column
        )

        if normalized in expected_species:
            rename[
                column
            ] = normalized

    table = table.rename(
        columns=rename
    )

    species_columns = [
        column
        for column in table.columns[1:]
        if column in expected_species
    ]

    return (
        table[
            [
                first,
                *species_columns,
            ]
        ],
        rename,
    )


def write_tsv_gz(
    table: pd.DataFrame,
    path: Path,
) -> None:
    table.to_csv(
        path,
        sep="\t",
        index=False,
        compression={
            "method": "gzip",
            "compresslevel": 6,
        },
    )


def classify_prevalence(
    fraction: float,
) -> str:
    if fraction >= 1.0:
        return "strict_core_100"

    if fraction >= 0.95:
        return "soft_core_95"

    if fraction >= 0.15:
        return "shell_15_95"

    return "cloud_lt15"


def write_metrics(
    path: Path,
    rows: list[
        tuple[str, object]
    ],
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
        "--results-dir",
        required=True,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    results = Path(
        args.results_dir
    ).expanduser().resolve()

    orthogroup_dir = (
        results
        / "Orthogroups"
    )
    membership_path = (
        orthogroup_dir
        / "Orthogroups.tsv"
    )
    count_path = (
        orthogroup_dir
        / "Orthogroups.GeneCount.tsv"
    )
    unassigned_path = (
        orthogroup_dir
        / "Orthogroups_UnassignedGenes.tsv"
    )

    manifest_path = (
        analysis
        / "20_rumen_pangenome"
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    cohort_membership_path = (
        analysis
        / "20_rumen_pangenome"
        / "00_manifest"
        / "cohort_membership_matrix_v01.tsv"
    )
    input_qa_path = (
        analysis
        / "20_rumen_pangenome"
        / "04_orthogroups"
        / "00_input_QA"
        / "phase10b_orthofinder_input_QA_v01.tsv"
    )

    required = [
        membership_path,
        count_path,
        manifest_path,
        cohort_membership_path,
        input_qa_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    manifest = pd.read_csv(
        manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    cohort_membership = pd.read_csv(
        cohort_membership_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    input_qa = pd.read_csv(
        input_qa_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(manifest) != EXPECTED_GENOMES:
        raise SystemExit(
            "Master manifest no longer contains "
            "447 genomes"
        )

    expected_species = set(
        manifest[
            "analysis_id"
        ]
    )

    input_qa_map = dict(
        zip(
            input_qa[
                "metric"
            ],
            input_qa[
                "value"
            ],
        )
    )

    if int(
        input_qa_map[
            "input_proteins"
        ]
    ) != EXPECTED_PROTEINS:
        raise SystemExit(
            "Phase 10B input protein count changed"
        )

    raw_counts = pd.read_csv(
        count_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    first_column = raw_counts.columns[0]
    rename = {}

    for column in raw_counts.columns[1:]:
        normalized = normalize_species_column(
            column
        )

        if normalized in expected_species:
            rename[
                column
            ] = normalized

    raw_counts = raw_counts.rename(
        columns=rename
    )

    species_columns = [
        column
        for column in raw_counts.columns
        if column in expected_species
    ]

    missing_species = sorted(
        expected_species
        - set(
            species_columns
        )
    )
    extra_species = sorted(
        set(
            species_columns
        )
        - expected_species
    )

    if missing_species or extra_species:
        raise SystemExit(
            "OrthoFinder species columns do not match "
            f"the 447-genome manifest. "
            f"missing={missing_species[:10]}; "
            f"extra={extra_species[:10]}"
        )

    assigned_counts = raw_counts[
        [
            first_column,
            *sorted(
                species_columns
            ),
        ]
    ].copy()
    assigned_counts = assigned_counts.rename(
        columns={
            first_column: "family_id"
        }
    )
    assigned_counts[
        "family_id"
    ] = assigned_counts[
        "family_id"
    ].astype(str)

    for column in species_columns:
        assigned_counts[
            column
        ] = pd.to_numeric(
            assigned_counts[
                column
            ],
            errors="raise",
        ).astype(
            np.int32
        )

    assigned_counts[
        "family_source"
    ] = (
        "orthofinder_assigned"
    )

    if (
        unassigned_path.is_file()
        and unassigned_path.stat().st_size > 0
    ):
        unassigned_membership, _ = (
            load_membership_table(
                unassigned_path,
                expected_species,
            )
        )
    else:
        unassigned_membership = pd.DataFrame()

    unassigned_count_rows = []
    unassigned_gene_rows = []

    if not unassigned_membership.empty:
        unassigned_first = (
            unassigned_membership.columns[
                0
            ]
        )

        for _, row in (
            unassigned_membership.iterrows()
        ):
            original_id = str(
                row[
                    unassigned_first
                ]
            )
            family_id = (
                "UNASSIGNED_"
                + original_id
            )
            count_row = {
                "family_id": family_id,
                "family_source": (
                    "orthofinder_unassigned"
                ),
            }

            for species in sorted(
                expected_species
            ):
                genes = split_genes(
                    row.get(
                        species,
                        "",
                    )
                )
                count_row[
                    species
                ] = len(
                    genes
                )

                for gene in genes:
                    unassigned_gene_rows.append(
                        {
                            "protein_id": gene,
                            "analysis_id": species,
                            "family_id": family_id,
                            "family_source": (
                                "orthofinder_unassigned"
                            ),
                        }
                    )

            unassigned_count_rows.append(
                count_row
            )

    if unassigned_count_rows:
        unassigned_counts = pd.DataFrame(
            unassigned_count_rows
        )
    else:
        unassigned_counts = pd.DataFrame(
            columns=[
                "family_id",
                *sorted(
                    expected_species
                ),
                "family_source",
            ]
        )

    for species in sorted(
        expected_species
    ):
        if species not in unassigned_counts:
            unassigned_counts[
                species
            ] = 0

        unassigned_counts[
            species
        ] = pd.to_numeric(
            unassigned_counts[
                species
            ],
            errors="raise",
        ).astype(
            np.int32
        )

    full_counts = pd.concat(
        [
            assigned_counts[
                [
                    "family_id",
                    *sorted(
                        expected_species
                    ),
                    "family_source",
                ]
            ],
            unassigned_counts[
                [
                    "family_id",
                    *sorted(
                        expected_species
                    ),
                    "family_source",
                ]
            ],
        ],
        ignore_index=True,
    )

    if full_counts[
        "family_id"
    ].duplicated().any():
        duplicates = full_counts.loc[
            full_counts[
                "family_id"
            ].duplicated(
                keep=False
            ),
            "family_id",
        ].tolist()

        raise SystemExit(
            "Duplicate family identifiers after "
            f"combining unassigned genes: "
            f"{duplicates[:10]}"
        )

    assigned_membership, _ = (
        load_membership_table(
            membership_path,
            expected_species,
        )
    )

    assigned_first = (
        assigned_membership.columns[
            0
        ]
    )
    gene_rows = []
    seen_genes: set[str] = set()
    duplicate_gene_ids = 0

    for _, row in (
        assigned_membership.iterrows()
    ):
        family_id = str(
            row[
                assigned_first
            ]
        )

        for species in sorted(
            expected_species
        ):
            genes = split_genes(
                row.get(
                    species,
                    "",
                )
            )

            for gene in genes:
                if gene in seen_genes:
                    duplicate_gene_ids += 1
                else:
                    seen_genes.add(
                        gene
                    )

                gene_rows.append(
                    {
                        "protein_id": gene,
                        "analysis_id": species,
                        "family_id": family_id,
                        "family_source": (
                            "orthofinder_assigned"
                        ),
                    }
                )

    for row in unassigned_gene_rows:
        gene = row[
            "protein_id"
        ]

        if gene in seen_genes:
            duplicate_gene_ids += 1
        else:
            seen_genes.add(
                gene
            )

        gene_rows.append(
            row
        )

    gene_map = pd.DataFrame(
        gene_rows
    )

    if len(
        gene_map
    ) != EXPECTED_PROTEINS:
        raise SystemExit(
            "Assigned plus unassigned protein rows "
            f"do not equal {EXPECTED_PROTEINS}: "
            f"observed={len(gene_map)}"
        )

    if duplicate_gene_ids != 0:
        raise SystemExit(
            f"{duplicate_gene_ids} protein IDs occur "
            "in more than one family"
        )

    species_order = sorted(
        expected_species
    )
    numeric_counts = full_counts[
        species_order
    ]
    full_presence = (
        numeric_counts > 0
    ).astype(
        np.uint8
    )

    represented_proteins = int(
        numeric_counts.to_numpy().sum()
    )

    if represented_proteins != EXPECTED_PROTEINS:
        raise SystemExit(
            "Family count matrix does not represent "
            f"all proteins: {represented_proteins}"
        )

    output_root = (
        analysis
        / "20_rumen_pangenome"
        / "04_orthogroups"
    )
    result_dir = (
        output_root
        / "02_family_matrices"
    )
    summary_dir = (
        output_root
        / "03_summary"
    )
    key_raw_dir = (
        output_root
        / "01_orthofinder_key_outputs"
    )

    for directory in (
        result_dir,
        summary_dir,
        key_raw_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    for source, destination in (
        (
            membership_path,
            key_raw_dir
            / "Orthogroups_v01.tsv",
        ),
        (
            count_path,
            key_raw_dir
            / "Orthogroups_GeneCount_v01.tsv",
        ),
        (
            unassigned_path,
            key_raw_dir
            / "Orthogroups_UnassignedGenes_v01.tsv",
        ),
    ):
        if source.is_file():
            shutil.copy2(
                source,
                destination,
            )

    counts_output = pd.concat(
        [
            full_counts[
                [
                    "family_id",
                    "family_source",
                ]
            ],
            numeric_counts,
        ],
        axis=1,
    )
    presence_output = pd.concat(
        [
            full_counts[
                [
                    "family_id",
                    "family_source",
                ]
            ],
            full_presence,
        ],
        axis=1,
    )

    write_tsv_gz(
        counts_output,
        result_dir
        / "R447_family_gene_count_matrix_v01.tsv.gz",
    )
    write_tsv_gz(
        presence_output,
        result_dir
        / "R447_family_presence_absence_matrix_v01.tsv.gz",
    )
    write_tsv_gz(
        gene_map.sort_values(
            [
                "analysis_id",
                "protein_id",
            ]
        ),
        result_dir
        / "protein_to_family_map_v01.tsv.gz",
    )

    cohort_membership = (
        cohort_membership.set_index(
            "analysis_id"
        )
    )
    cohort_registry_rows = []
    family_summary = full_counts[
        [
            "family_id",
            "family_source",
        ]
    ].copy()

    for cohort in COHORTS:
        if cohort not in (
            cohort_membership.columns
        ):
            raise SystemExit(
                f"Cohort missing from membership "
                f"matrix: {cohort}"
            )

        members = [
            species
            for species in species_order
            if (
                species
                in cohort_membership.index
                and str(
                    cohort_membership.loc[
                        species,
                        cohort,
                    ]
                ).lower()
                == "true"
            )
        ]

        cohort_counts = numeric_counts[
            members
        ]
        cohort_presence = full_presence[
            members
        ]

        write_tsv_gz(
            pd.concat(
                [
                    full_counts[
                        [
                            "family_id",
                            "family_source",
                        ]
                    ],
                    cohort_counts,
                ],
                axis=1,
            ),
            result_dir
            / f"{cohort}_family_gene_count_matrix_v01.tsv.gz",
        )
        write_tsv_gz(
            pd.concat(
                [
                    full_counts[
                        [
                            "family_id",
                            "family_source",
                        ]
                    ],
                    cohort_presence,
                ],
                axis=1,
            ),
            result_dir
            / f"{cohort}_family_presence_absence_matrix_v01.tsv.gz",
        )

        prevalence_count = (
            cohort_presence.sum(
                axis=1
            )
        )
        prevalence_fraction = (
            prevalence_count
            / len(
                members
            )
        )

        family_summary[
            f"{cohort}_prevalence_count"
        ] = prevalence_count.astype(
            np.int32
        )
        family_summary[
            f"{cohort}_prevalence_fraction"
        ] = prevalence_fraction
        family_summary[
            f"{cohort}_class_descriptive"
        ] = prevalence_fraction.map(
            classify_prevalence
        )

        class_counts = (
            prevalence_fraction.map(
                classify_prevalence
            )
            .value_counts()
        )

        for family_class, count in (
            class_counts.items()
        ):
            cohort_registry_rows.append(
                {
                    "cohort_id": cohort,
                    "cohort_genomes": len(
                        members
                    ),
                    "family_class": (
                        family_class
                    ),
                    "family_count": int(
                        count
                    ),
                }
            )

    cluster_map = manifest.set_index(
        "analysis_id"
    )[
        "cluster_id"
    ].to_dict()

    all_clusters = sorted(
        set(
            cluster_map.values()
        )
    )

    if len(
        all_clusters
    ) != 146:
        raise SystemExit(
            "Expected 146 ANI clusters for "
            "cluster-collapsed matrix"
        )

    cluster_presence = pd.DataFrame(
        index=full_presence.index
    )

    for cluster in all_clusters:
        members = [
            species
            for species in species_order
            if cluster_map[
                species
            ] == cluster
        ]

        cluster_presence[
            cluster
        ] = full_presence[
            members
        ].max(
            axis=1
        )

    hqmq_members = set(
        cohort_membership.index[
            cohort_membership[
                "R263_HQMQ"
            ].astype(str).str.lower().eq(
                "true"
            )
        ]
    )
    hqmq_clusters = sorted(
        {
            cluster_map[
                species
            ]
            for species in hqmq_members
        }
    )

    if len(
        hqmq_clusters
    ) != 85:
        raise SystemExit(
            f"Expected 85 ANI clusters with at "
            f"least one HQ/MQ genome; observed "
            f"{len(hqmq_clusters)}"
        )

    hqmq_cluster_presence = pd.DataFrame(
        index=full_presence.index
    )

    for cluster in hqmq_clusters:
        members = [
            species
            for species in species_order
            if (
                species in hqmq_members
                and cluster_map[
                    species
                ] == cluster
            )
        ]

        hqmq_cluster_presence[
            cluster
        ] = full_presence[
            members
        ].max(
            axis=1
        )

    write_tsv_gz(
        pd.concat(
            [
                full_counts[
                    [
                        "family_id",
                        "family_source",
                    ]
                ],
                cluster_presence,
            ],
            axis=1,
        ),
        result_dir
        / "R146_all_member_cluster_collapsed_presence_v01.tsv.gz",
    )
    write_tsv_gz(
        pd.concat(
            [
                full_counts[
                    [
                        "family_id",
                        "family_source",
                    ]
                ],
                hqmq_cluster_presence,
            ],
            axis=1,
        ),
        result_dir
        / "R85_HQMQ_cluster_collapsed_presence_v01.tsv.gz",
    )

    family_summary[
        "R146_all_member_cluster_prevalence_count"
    ] = cluster_presence.sum(
        axis=1
    ).astype(
        np.int32
    )
    family_summary[
        "R146_all_member_cluster_prevalence_fraction"
    ] = (
        cluster_presence.sum(
            axis=1
        )
        / 146
    )
    family_summary[
        "R85_HQMQ_cluster_prevalence_count"
    ] = hqmq_cluster_presence.sum(
        axis=1
    ).astype(
        np.int32
    )
    family_summary[
        "R85_HQMQ_cluster_prevalence_fraction"
    ] = (
        hqmq_cluster_presence.sum(
            axis=1
        )
        / 85
    )
    family_summary[
        "total_gene_count"
    ] = numeric_counts.sum(
        axis=1
    ).astype(
        np.int32
    )
    family_summary[
        "R447_genome_prevalence_count"
    ] = full_presence.sum(
        axis=1
    ).astype(
        np.int32
    )
    family_summary[
        "R447_genome_prevalence_fraction"
    ] = (
        full_presence.sum(
            axis=1
        )
        / EXPECTED_GENOMES
    )
    family_summary[
        "maximum_copy_number"
    ] = numeric_counts.max(
        axis=1
    ).astype(
        np.int32
    )

    write_tsv_gz(
        family_summary,
        summary_dir
        / "orthogroup_family_summary_v01.tsv.gz",
    )

    per_genome = pd.DataFrame(
        {
            "analysis_id": (
                species_order
            ),
            "input_proteins": [
                int(
                    numeric_counts[
                        species
                    ].sum()
                )
                for species
                in species_order
            ],
            "assigned_to_orthogroups": [
                int(
                    assigned_counts[
                        species
                    ].sum()
                )
                for species
                in species_order
            ],
            "unassigned_proteins": [
                int(
                    unassigned_counts[
                        species
                    ].sum()
                )
                for species
                in species_order
            ],
            "families_present": [
                int(
                    full_presence[
                        species
                    ].sum()
                )
                for species
                in species_order
            ],
        }
    )
    per_genome[
        "assigned_fraction"
    ] = (
        per_genome[
            "assigned_to_orthogroups"
        ]
        / per_genome[
            "input_proteins"
        ]
    )
    per_genome[
        "cluster_id"
    ] = per_genome[
        "analysis_id"
    ].map(
        cluster_map
    )
    quality_map = manifest.set_index(
        "analysis_id"
    )[
        "checkm2_quality_tier"
    ].to_dict()
    completeness_map = (
        manifest.set_index(
            "analysis_id"
        )[
            "checkm2_completeness"
        ].to_dict()
    )
    per_genome[
        "quality_tier"
    ] = per_genome[
        "analysis_id"
    ].map(
        quality_map
    )
    per_genome[
        "checkm2_completeness"
    ] = per_genome[
        "analysis_id"
    ].map(
        completeness_map
    )

    per_genome.to_csv(
        summary_dir
        / "per_genome_orthogroup_assignment_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(
        cohort_registry_rows
    ).to_csv(
        summary_dir
        / "descriptive_family_class_counts_by_cohort_v01.tsv",
        sep="\t",
        index=False,
    )

    assigned_proteins = int(
        assigned_counts[
            species_order
        ].to_numpy().sum()
    )
    unassigned_proteins = int(
        unassigned_counts[
            species_order
        ].to_numpy().sum()
    )

    qa_rows = [
        (
            "input_genomes",
            EXPECTED_GENOMES,
        ),
        (
            "input_proteins",
            EXPECTED_PROTEINS,
        ),
        (
            "orthofinder_assigned_families",
            len(
                assigned_counts
            ),
        ),
        (
            "orthofinder_unassigned_families",
            len(
                unassigned_counts
            ),
        ),
        (
            "complete_family_universe",
            len(
                full_counts
            ),
        ),
        (
            "assigned_proteins",
            assigned_proteins,
        ),
        (
            "unassigned_proteins",
            unassigned_proteins,
        ),
        (
            "assigned_fraction",
            assigned_proteins
            / EXPECTED_PROTEINS,
        ),
        (
            "represented_proteins",
            represented_proteins,
        ),
        (
            "duplicate_protein_family_assignments",
            duplicate_gene_ids,
        ),
        (
            "orthofinder_species_columns",
            len(
                species_columns
            ),
        ),
        (
            "all_member_ANI_clusters",
            len(
                all_clusters
            ),
        ),
        (
            "ANI_clusters_with_HQMQ_member",
            len(
                hqmq_clusters
            ),
        ),
        (
            "R447_families_present_in_at_least_one_genome",
            int(
                (
                    full_presence.sum(
                        axis=1
                    )
                    > 0
                ).sum()
            ),
        ),
    ]

    write_metrics(
        summary_dir
        / "phase10b_orthogroup_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "input_genome_count_447": (
            len(
                species_columns
            )
            == EXPECTED_GENOMES
        ),
        "all_input_proteins_represented": (
            represented_proteins
            == EXPECTED_PROTEINS
        ),
        "protein_family_assignments_unique": (
            duplicate_gene_ids
            == 0
        ),
        "cluster_collapsed_count_146": (
            len(
                all_clusters
            )
            == 146
        ),
        "HQMQ_cluster_count_85": (
            len(
                hqmq_clusters
            )
            == 85
        ),
        "family_ids_unique": (
            not full_counts[
                "family_id"
            ].duplicated().any()
        ),
    }

    check_table = pd.DataFrame(
        [
            {
                "check": key,
                "passed": bool(
                    value
                ),
            }
            for key, value
            in checks.items()
        ]
    )
    check_table.to_csv(
        summary_dir
        / "phase10b_expected_checks_v01.tsv",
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
            "Phase 10B checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10B orthogroup QA:"
    )

    for key, value in qa_rows:
        print(
            f"{key}: {value}"
        )

    print(
        "\n[DONE] Unified orthogroup and "
        "singleton-family matrices were generated."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
