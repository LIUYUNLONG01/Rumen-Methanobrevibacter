#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


EXPECTED = {
    "genomes": 447,
    "proteins": 701799,
    "families": 17673,
    "assigned_families": 7782,
    "unassigned_families": 9891,
    "ANI_clusters": 146,
    "HQMQ_clusters": 85,
    "short_proteins": 27574,
}

COHORTS = {
    "R447_ALL_TARGET": {
        "count_column": (
            "R447_ALL_TARGET_prevalence_count"
        ),
        "fraction_column": (
            "R447_ALL_TARGET_prevalence_fraction"
        ),
        "units": 447,
        "unit_type": "genome",
    },
    "R263_HQMQ": {
        "count_column": (
            "R263_HQMQ_prevalence_count"
        ),
        "fraction_column": (
            "R263_HQMQ_prevalence_fraction"
        ),
        "units": 263,
        "unit_type": "genome",
    },
    "R146_CLUSTER_REP": {
        "count_column": (
            "R146_CLUSTER_REP_prevalence_count"
        ),
        "fraction_column": (
            "R146_CLUSTER_REP_prevalence_fraction"
        ),
        "units": 146,
        "unit_type": "genome representative",
    },
    "R78_CLUSTER_REP_HQMQ": {
        "count_column": (
            "R78_CLUSTER_REP_HQMQ_prevalence_count"
        ),
        "fraction_column": (
            "R78_CLUSTER_REP_HQMQ_prevalence_fraction"
        ),
        "units": 78,
        "unit_type": "HQ/MQ genome representative",
    },
    "R146_MCR_CONTEXT_REP": {
        "count_column": (
            "R146_MCR_CONTEXT_REP_prevalence_count"
        ),
        "fraction_column": (
            "R146_MCR_CONTEXT_REP_prevalence_fraction"
        ),
        "units": 146,
        "unit_type": "MCR-context representative",
    },
    "R146_ALL_MEMBER_CLUSTER": {
        "count_column": (
            "R146_all_member_cluster_prevalence_count"
        ),
        "fraction_column": (
            "R146_all_member_cluster_prevalence_fraction"
        ),
        "units": 146,
        "unit_type": "ANI99/AF50 cluster",
    },
    "R85_HQMQ_CLUSTER": {
        "count_column": (
            "R85_HQMQ_cluster_prevalence_count"
        ),
        "fraction_column": (
            "R85_HQMQ_cluster_prevalence_fraction"
        ),
        "units": 85,
        "unit_type": (
            "ANI99/AF50 cluster with an HQ/MQ member"
        ),
    },
}

PREVALENCE_ORDER = [
    "strict_core_100",
    "persistent_95_100",
    "near_core_90_95",
    "shell_15_90",
    "cloud_2_15",
    "rare_non_singleton_lt2",
    "singleton_one_unit",
    "absent",
]

UNIVERSE_ORDER = [
    "complete_family_universe",
    "assigned_orthogroups",
    "assigned_non_short_dominated",
]


def read_tsv(
    path: Path,
    dtype: object | None = None,
) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(
            f"Required input missing: {path}"
        )

    return pd.read_csv(
        path,
        sep="\t",
        dtype=dtype,
        keep_default_na=False,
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


def classify_prevalence(
    count: int,
    total: int,
) -> str:
    if count <= 0:
        return "absent"

    if count == total:
        return "strict_core_100"

    fraction = count / total

    if fraction >= 0.95:
        return "persistent_95_100"

    if fraction >= 0.90:
        return "near_core_90_95"

    if fraction >= 0.15:
        return "shell_15_90"

    if fraction >= 0.02:
        return "cloud_2_15"

    if count == 1:
        return "singleton_one_unit"

    return "rare_non_singleton_lt2"


def estimate_latent_prevalence(
    presence: np.ndarray,
    detection: np.ndarray,
    max_iterations: int = 100,
    tolerance: float = 1e-10,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    y = presence.astype(
        np.float64,
        copy=False,
    )
    q = np.clip(
        detection.astype(
            np.float64,
            copy=False,
        ),
        1e-8,
        1.0 - 1e-10,
    )

    observed_count = y.sum(
        axis=1
    )
    p = np.clip(
        observed_count
        / q.sum(),
        1e-8,
        1.0 - 1e-8,
    )
    p[
        observed_count == 0
    ] = 1e-8

    absent = 1.0 - y

    for _ in range(
        max_iterations
    ):
        denominator = np.clip(
            1.0
            - p[:, None]
            * q[None, :],
            1e-12,
            None,
        )

        gradient = (
            observed_count / p
            - np.sum(
                absent
                * q[None, :]
                / denominator,
                axis=1,
            )
        )
        hessian = (
            -observed_count
            / np.square(
                p
            )
            - np.sum(
                absent
                * np.square(
                    q[None, :]
                )
                / np.square(
                    denominator
                ),
                axis=1,
            )
        )

        update = np.divide(
            gradient,
            hessian,
            out=np.zeros_like(
                gradient
            ),
            where=(
                np.abs(
                    hessian
                )
                > 1e-14
            ),
        )
        new_p = np.clip(
            p - update,
            1e-8,
            1.0 - 1e-8,
        )

        if np.max(
            np.abs(
                new_p - p
            )
        ) < tolerance:
            p = new_p
            break

        p = new_p

    boundary_p = (
        1.0 - 1e-10
    )
    boundary_denominator = np.clip(
        1.0
        - boundary_p
        * q[None, :],
        1e-12,
        None,
    )
    boundary_gradient = (
        observed_count
        / boundary_p
        - np.sum(
            absent
            * q[None, :]
            / boundary_denominator,
            axis=1,
        )
    )
    p[
        boundary_gradient > 0
    ] = 1.0
    p[
        observed_count == 0
    ] = 0.0

    p_for_information = np.clip(
        p,
        1e-8,
        1.0 - 1e-8,
    )
    denominator = np.clip(
        1.0
        - p_for_information[:, None]
        * q[None, :],
        1e-12,
        None,
    )
    information = (
        observed_count
        / np.square(
            p_for_information
        )
        + np.sum(
            absent
            * np.square(
                q[None, :]
            )
            / np.square(
                denominator
            ),
            axis=1,
        )
    )
    standard_error = np.divide(
        1.0,
        np.sqrt(
            information
        ),
        out=np.full_like(
            information,
            np.nan,
        ),
        where=(
            information > 0
        ),
    )
    lower = np.clip(
        p
        - 1.96
        * standard_error,
        0.0,
        1.0,
    )
    upper = np.clip(
        p
        + 1.96
        * standard_error,
        0.0,
        1.0,
    )

    expected_observed_fraction = np.mean(
        p[:, None]
        * q[None, :],
        axis=1,
    )

    return (
        p,
        standard_error,
        lower,
        upper,
        expected_observed_fraction,
    )


def load_presence_matrix(
    path: Path,
    family_ids: pd.Series,
) -> tuple[
    pd.DataFrame,
    np.ndarray,
]:
    table = read_tsv(
        path
    )

    if not table[
        "family_id"
    ].equals(
        family_ids
    ):
        raise SystemExit(
            f"Family order differs in matrix: {path}"
        )

    unit_columns = [
        column
        for column in table.columns
        if column
        not in {
            "family_id",
            "family_source",
        }
    ]

    matrix = table[
        unit_columns
    ].to_numpy(
        dtype=np.uint8,
        copy=True,
    )

    if not np.isin(
        matrix,
        [
            0,
            1,
        ],
    ).all():
        raise SystemExit(
            f"Presence matrix is not binary: {path}"
        )

    return table, matrix


def load_count_matrix(
    path: Path,
    family_ids: pd.Series,
) -> tuple[
    pd.DataFrame,
    np.ndarray,
]:
    table = read_tsv(
        path
    )

    if not table[
        "family_id"
    ].equals(
        family_ids
    ):
        raise SystemExit(
            f"Family order differs in count matrix: {path}"
        )

    unit_columns = [
        column
        for column in table.columns
        if column
        not in {
            "family_id",
            "family_source",
        }
    ]

    matrix = table[
        unit_columns
    ].to_numpy(
        dtype=np.int32,
        copy=True,
    )

    if (
        matrix < 0
    ).any():
        raise SystemExit(
            f"Negative gene count detected: {path}"
        )

    return table, matrix


def accumulation_analysis(
    matrix: np.ndarray,
    cohort_id: str,
    universe_masks: dict[
        str,
        np.ndarray,
    ],
    replicates: int,
    seed: int,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
]:
    family_count, unit_count = (
        matrix.shape
    )
    rng = np.random.default_rng(
        seed
    )
    replicate_rows = []
    fit_rows = []

    n_values = np.arange(
        1,
        unit_count + 1,
    )

    for replicate in range(
        1,
        replicates + 1,
    ):
        order = rng.permutation(
            unit_count
        )
        seen = np.zeros(
            family_count,
            dtype=bool,
        )
        occurrence = np.zeros(
            family_count,
            dtype=np.int32,
        )
        previous = {
            universe: 0
            for universe
            in universe_masks
        }
        curves = {
            universe: {
                "cumulative": np.zeros(
                    unit_count,
                    dtype=np.int32,
                ),
                "new": np.zeros(
                    unit_count,
                    dtype=np.int32,
                ),
                "strict_core": np.zeros(
                    unit_count,
                    dtype=np.int32,
                ),
            }
            for universe
            in universe_masks
        }

        for step_index, column_index in enumerate(
            order
        ):
            present = (
                matrix[
                    :,
                    column_index,
                ]
                > 0
            )
            seen |= present
            occurrence += present.astype(
                np.int32
            )
            sampled_units = (
                step_index + 1
            )

            for universe, mask in (
                universe_masks.items()
            ):
                cumulative = int(
                    np.count_nonzero(
                        seen & mask
                    )
                )
                newly_observed = (
                    cumulative
                    - previous[
                        universe
                    ]
                )
                strict_core = int(
                    np.count_nonzero(
                        (
                            occurrence
                            == sampled_units
                        )
                        & mask
                    )
                )
                previous[
                    universe
                ] = cumulative
                curves[
                    universe
                ][
                    "cumulative"
                ][
                    step_index
                ] = cumulative
                curves[
                    universe
                ][
                    "new"
                ][
                    step_index
                ] = newly_observed
                curves[
                    universe
                ][
                    "strict_core"
                ][
                    step_index
                ] = strict_core

        for universe, values in (
            curves.items()
        ):
            use = (
                n_values >= 10
            )
            gamma = float(
                np.polyfit(
                    np.log(
                        n_values[
                            use
                        ]
                    ),
                    np.log(
                        values[
                            "cumulative"
                        ][
                            use
                        ]
                    ),
                    1,
                )[0]
            )

            positive_new = (
                use
                & (
                    values[
                        "new"
                    ]
                    > 0
                )
            )

            if (
                positive_new.sum()
                >= 10
            ):
                alpha = float(
                    -np.polyfit(
                        np.log(
                            n_values[
                                positive_new
                            ]
                        ),
                        np.log(
                            values[
                                "new"
                            ][
                                positive_new
                            ]
                        ),
                        1,
                    )[0]
                )
            else:
                alpha = float(
                    "nan"
                )

            fit_rows.append(
                {
                    "cohort_id": (
                        cohort_id
                    ),
                    "universe": (
                        universe
                    ),
                    "replicate": (
                        replicate
                    ),
                    "unit_count": (
                        unit_count
                    ),
                    "heaps_gamma_cumulative": (
                        gamma
                    ),
                    "new_family_alpha": (
                        alpha
                    ),
                    "final_cumulative_families": int(
                        values[
                            "cumulative"
                        ][
                            -1
                        ]
                    ),
                    "families_added_by_final_unit": int(
                        values[
                            "new"
                        ][
                            -1
                        ]
                    ),
                    "final_strict_core_families": int(
                        values[
                            "strict_core"
                        ][
                            -1
                        ]
                    ),
                }
            )

            for index, sampled_units in enumerate(
                n_values
            ):
                replicate_rows.append(
                    {
                        "cohort_id": (
                            cohort_id
                        ),
                        "universe": (
                            universe
                        ),
                        "replicate": (
                            replicate
                        ),
                        "sampled_units": int(
                            sampled_units
                        ),
                        "cumulative_families": int(
                            values[
                                "cumulative"
                            ][
                                index
                            ]
                        ),
                        "new_families": int(
                            values[
                                "new"
                            ][
                                index
                            ]
                        ),
                        "strict_core_families": int(
                            values[
                                "strict_core"
                            ][
                                index
                            ]
                        ),
                    }
                )

    replicates_table = pd.DataFrame(
        replicate_rows
    )
    fits_table = pd.DataFrame(
        fit_rows
    )

    summary_rows = []

    for (
        current_cohort,
        universe,
        sampled_units,
    ), group in replicates_table.groupby(
        [
            "cohort_id",
            "universe",
            "sampled_units",
        ],
        sort=False,
    ):
        row = {
            "cohort_id": (
                current_cohort
            ),
            "universe": (
                universe
            ),
            "sampled_units": (
                sampled_units
            ),
            "replicates": len(
                group
            ),
        }

        for metric in (
            "cumulative_families",
            "new_families",
            "strict_core_families",
        ):
            values = group[
                metric
            ].to_numpy(
                dtype=float
            )
            row[
                f"{metric}_mean"
            ] = float(
                values.mean()
            )
            row[
                f"{metric}_median"
            ] = float(
                np.median(
                    values
                )
            )
            row[
                f"{metric}_q025"
            ] = float(
                np.quantile(
                    values,
                    0.025,
                )
            )
            row[
                f"{metric}_q975"
            ] = float(
                np.quantile(
                    values,
                    0.975,
                )
            )

        summary_rows.append(
            row
        )

    return (
        replicates_table,
        pd.DataFrame(
            summary_rows
        ),
        fits_table,
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--replicates",
        type=int,
        default=500,
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=20260729,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    phase10a = (
        analysis
        / "20_rumen_pangenome"
    )
    phase10b = (
        phase10a
        / "04_orthogroups"
    )
    matrices = (
        phase10b
        / "02_family_matrices"
    )
    summaries = (
        phase10b
        / "03_summary"
    )
    input_qa = (
        phase10b
        / "00_input_QA"
    )

    family_path = (
        summaries
        / "orthogroup_family_summary_v01.tsv.gz"
    )
    per_genome_path = (
        summaries
        / "per_genome_orthogroup_assignment_v01.tsv"
    )
    phase10b_qa_path = (
        summaries
        / "phase10b_orthogroup_QA_v01.tsv"
    )
    protein_map_path = (
        matrices
        / "protein_to_family_map_v01.tsv.gz"
    )
    short_path = (
        input_qa
        / "short_proteins_lt50aa_registry_v01.tsv.gz"
    )
    manifest_path = (
        phase10a
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )

    required = [
        family_path,
        per_genome_path,
        phase10b_qa_path,
        protein_map_path,
        short_path,
        manifest_path,
        matrices
        / "R146_all_member_cluster_collapsed_presence_v01.tsv.gz",
        matrices
        / "R85_HQMQ_cluster_collapsed_presence_v01.tsv.gz",
        matrices
        / "R263_HQMQ_family_gene_count_matrix_v01.tsv.gz",
        matrices
        / "R78_CLUSTER_REP_HQMQ_family_gene_count_matrix_v01.tsv.gz",
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required Phase 10A/10B input missing: "
                f"{path}"
            )

    family = read_tsv(
        family_path
    )
    per_genome = read_tsv(
        per_genome_path
    )
    phase10b_qa = read_tsv(
        phase10b_qa_path
    )
    protein_map = read_tsv(
        protein_map_path,
        dtype=str,
    )
    short = read_tsv(
        short_path
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )

    phase10b_map = dict(
        zip(
            phase10b_qa[
                "metric"
            ],
            phase10b_qa[
                "value"
            ],
        )
    )

    checks_from_phase10b = {
        "genomes": int(
            float(
                phase10b_map[
                    "input_genomes"
                ]
            )
        ),
        "proteins": int(
            float(
                phase10b_map[
                    "input_proteins"
                ]
            )
        ),
        "families": int(
            float(
                phase10b_map[
                    "complete_family_universe"
                ]
            )
        ),
        "assigned_families": int(
            float(
                phase10b_map[
                    "orthofinder_assigned_families"
                ]
            )
        ),
        "unassigned_families": int(
            float(
                phase10b_map[
                    "orthofinder_unassigned_families"
                ]
            )
        ),
        "ANI_clusters": int(
            float(
                phase10b_map[
                    "all_member_ANI_clusters"
                ]
            )
        ),
        "HQMQ_clusters": int(
            float(
                phase10b_map[
                    "ANI_clusters_with_HQMQ_member"
                ]
            )
        ),
    }

    for key, expected in EXPECTED.items():
        if key == "short_proteins":
            observed = len(
                short
            )
        else:
            observed = checks_from_phase10b[
                key
            ]

        if observed != expected:
            raise SystemExit(
                f"Frozen input changed for {key}: "
                f"expected={expected}; "
                f"observed={observed}"
            )

    if len(
        family
    ) != EXPECTED[
        "families"
    ]:
        raise SystemExit(
            "Family-summary row count changed"
        )

    if family[
        "family_id"
    ].duplicated().any():
        raise SystemExit(
            "Family identifiers are not unique"
        )

    if len(
        protein_map
    ) != EXPECTED[
        "proteins"
    ]:
        raise SystemExit(
            "Protein-to-family map is incomplete"
        )

    if protein_map[
        "protein_id"
    ].duplicated().any():
        raise SystemExit(
            "Protein IDs are duplicated in the "
            "protein-to-family map"
        )

    short_family = short[
        [
            "protein_id",
            "length_aa",
        ]
    ].merge(
        protein_map[
            [
                "protein_id",
                "family_id",
            ]
        ],
        on="protein_id",
        how="left",
        validate="one_to_one",
    )

    if short_family[
        "family_id"
    ].isna().any():
        raise SystemExit(
            "Some short proteins lack family assignments"
        )

    short_counts = (
        short_family.groupby(
            "family_id"
        )
        .size()
        .rename(
            "short_gene_count"
        )
    )

    family = family.merge(
        short_counts,
        left_on="family_id",
        right_index=True,
        how="left",
        validate="one_to_one",
    )
    family[
        "short_gene_count"
    ] = family[
        "short_gene_count"
    ].fillna(
        0
    ).astype(
        np.int32
    )
    family[
        "short_gene_fraction"
    ] = (
        family[
            "short_gene_count"
        ]
        / family[
            "total_gene_count"
        ]
    )
    family[
        "contains_short_protein"
    ] = (
        family[
            "short_gene_count"
        ]
        > 0
    )
    family[
        "short_only_family"
    ] = np.isclose(
        family[
            "short_gene_fraction"
        ],
        1.0,
    )
    family[
        "short_dominated_ge80pct"
    ] = (
        family[
            "short_gene_fraction"
        ]
        >= 0.80
    )

    universe_masks = {
        "complete_family_universe": np.ones(
            len(
                family
            ),
            dtype=bool,
        ),
        "assigned_orthogroups": family[
            "family_source"
        ].eq(
            "orthofinder_assigned"
        ).to_numpy(),
        "assigned_non_short_dominated": (
            family[
                "family_source"
            ].eq(
                "orthofinder_assigned"
            )
            & (
                ~family[
                    "short_dominated_ge80pct"
                ]
            )
        ).to_numpy(),
    }

    prevalence_rows = []
    threshold_rows = []
    thresholds = [
        1.00,
        0.99,
        0.95,
        0.90,
        0.75,
        0.50,
        0.15,
        0.02,
    ]

    for cohort_id, specification in (
        COHORTS.items()
    ):
        count_column = specification[
            "count_column"
        ]
        fraction_column = specification[
            "fraction_column"
        ]
        total_units = specification[
            "units"
        ]

        if (
            count_column
            not in family.columns
            or fraction_column
            not in family.columns
        ):
            raise SystemExit(
                f"Family-summary columns missing "
                f"for {cohort_id}"
            )

        counts = family[
            count_column
        ].astype(
            int
        ).to_numpy()
        fractions = family[
            fraction_column
        ].astype(
            float
        ).to_numpy()

        strata = np.array(
            [
                classify_prevalence(
                    int(
                        count
                    ),
                    total_units,
                )
                for count in counts
            ],
            dtype=object,
        )

        family[
            f"{cohort_id}_prevalence_stratum_v01"
        ] = strata

        for universe, mask in (
            universe_masks.items()
        ):
            for stratum in (
                PREVALENCE_ORDER
            ):
                prevalence_rows.append(
                    {
                        "cohort_id": (
                            cohort_id
                        ),
                        "unit_type": (
                            specification[
                                "unit_type"
                            ]
                        ),
                        "total_units": (
                            total_units
                        ),
                        "universe": (
                            universe
                        ),
                        "prevalence_stratum": (
                            stratum
                        ),
                        "family_count": int(
                            np.count_nonzero(
                                (
                                    strata
                                    == stratum
                                )
                                & mask
                            )
                        ),
                    }
                )

            for threshold in thresholds:
                threshold_rows.append(
                    {
                        "cohort_id": (
                            cohort_id
                        ),
                        "unit_type": (
                            specification[
                                "unit_type"
                            ]
                        ),
                        "total_units": (
                            total_units
                        ),
                        "universe": (
                            universe
                        ),
                        "minimum_prevalence_fraction": (
                            threshold
                        ),
                        "family_count": int(
                            np.count_nonzero(
                                (
                                    fractions
                                    >= threshold
                                    - 1e-12
                                )
                                & mask
                            )
                        ),
                    }
                )

    cluster_table, cluster_matrix = (
        load_presence_matrix(
            matrices
            / "R146_all_member_cluster_collapsed_presence_v01.tsv.gz",
            family[
                "family_id"
            ],
        )
    )
    hqmq_cluster_table, hqmq_cluster_matrix = (
        load_presence_matrix(
            matrices
            / "R85_HQMQ_cluster_collapsed_presence_v01.tsv.gz",
            family[
                "family_id"
            ],
        )
    )
    r263_count_table, r263_counts = (
        load_count_matrix(
            matrices
            / "R263_HQMQ_family_gene_count_matrix_v01.tsv.gz",
            family[
                "family_id"
            ],
        )
    )
    r78_count_table, r78_counts = (
        load_count_matrix(
            matrices
            / "R78_CLUSTER_REP_HQMQ_family_gene_count_matrix_v01.tsv.gz",
            family[
                "family_id"
            ],
        )
    )

    cluster_columns = [
        column
        for column in cluster_table.columns
        if column
        not in {
            "family_id",
            "family_source",
        }
    ]

    if len(
        cluster_columns
    ) != EXPECTED[
        "ANI_clusters"
    ]:
        raise SystemExit(
            "Cluster-collapsed matrix no longer "
            "contains 146 clusters"
        )

    manifest[
        "checkm2_completeness_numeric"
    ] = pd.to_numeric(
        manifest[
            "checkm2_completeness"
        ],
        errors="raise",
    ) / 100.0

    detection_rows = []

    for cluster_id in cluster_columns:
        group = manifest[
            manifest[
                "cluster_id"
            ].eq(
                cluster_id
            )
        ]

        if group.empty:
            raise SystemExit(
                f"Cluster missing from master manifest: "
                f"{cluster_id}"
            )

        completeness = np.clip(
            group[
                "checkm2_completeness_numeric"
            ].to_numpy(
                dtype=float
            ),
            1e-8,
            1.0,
        )
        detection = float(
            1.0
            - np.prod(
                1.0
                - completeness
            )
        )

        detection_rows.append(
            {
                "cluster_id": (
                    cluster_id
                ),
                "genome_count": len(
                    group
                ),
                "maximum_completeness": float(
                    completeness.max()
                ),
                "mean_completeness": float(
                    completeness.mean()
                ),
                "core_family_detection_probability": (
                    detection
                ),
            }
        )

    detection_table = pd.DataFrame(
        detection_rows
    )
    detection_vector = detection_table[
        "core_family_detection_probability"
    ].to_numpy(
        dtype=float
    )

    (
        adjusted_prevalence,
        adjusted_se,
        adjusted_lower,
        adjusted_upper,
        expected_observed_fraction,
    ) = estimate_latent_prevalence(
        cluster_matrix,
        detection_vector,
    )

    observed_cluster_fraction = (
        cluster_matrix.mean(
            axis=1
        )
    )

    adjusted = pd.DataFrame(
        {
            "family_id": family[
                "family_id"
            ],
            "family_source": family[
                "family_source"
            ],
            "observed_R146_cluster_prevalence": (
                observed_cluster_fraction
            ),
            "completeness_adjusted_cluster_prevalence_MLE": (
                adjusted_prevalence
            ),
            "adjusted_prevalence_standard_error": (
                adjusted_se
            ),
            "adjusted_prevalence_lower95_wald": (
                adjusted_lower
            ),
            "adjusted_prevalence_upper95_wald": (
                adjusted_upper
            ),
            "model_expected_observed_fraction": (
                expected_observed_fraction
            ),
            "R85_HQMQ_cluster_prevalence": family[
                "R85_HQMQ_cluster_prevalence_fraction"
            ].astype(
                float
            ),
            "R263_HQMQ_genome_prevalence": family[
                "R263_HQMQ_prevalence_fraction"
            ].astype(
                float
            ),
        }
    )

    tier_a = (
        adjusted[
            "R85_HQMQ_cluster_prevalence"
        ].ge(
            0.95
        )
        & adjusted[
            "R263_HQMQ_genome_prevalence"
        ].ge(
            0.95
        )
    )
    tier_c = adjusted[
        "completeness_adjusted_cluster_prevalence_MLE"
    ].ge(
        0.95
    )
    tier_b = (
        tier_c
        & adjusted[
            "R85_HQMQ_cluster_prevalence"
        ].ge(
            0.90
        )
        & adjusted[
            "R263_HQMQ_genome_prevalence"
        ].ge(
            0.90
        )
    )

    if not (
        np.all(
            ~tier_a
            | tier_b
        )
        and np.all(
            ~tier_b
            | tier_c
        )
    ):
        raise SystemExit(
            "Persistent-family tiers are not nested"
        )

    adjusted[
        "tier_A_conservative_observed_persistent"
    ] = tier_a
    adjusted[
        "tier_B_cross_cohort_adjusted_persistent"
    ] = tier_b
    adjusted[
        "tier_C_model_adjusted_candidate"
    ] = tier_c
    adjusted[
        "adjusted_lower95_ge90"
    ] = (
        adjusted[
            "adjusted_prevalence_lower95_wald"
        ]
        >= 0.90
    )
    adjusted[
        "persistent_tier_v01"
    ] = np.select(
        [
            tier_a,
            tier_b,
            tier_c,
        ],
        [
            "Tier_A_conservative_observed",
            "Tier_B_cross_cohort_adjusted",
            "Tier_C_model_only_adjusted",
        ],
        default="not_persistent",
    )

    family = family.merge(
        adjusted[
            [
                "family_id",
                "completeness_adjusted_cluster_prevalence_MLE",
                "adjusted_prevalence_lower95_wald",
                "tier_A_conservative_observed_persistent",
                "tier_B_cross_cohort_adjusted_persistent",
                "tier_C_model_adjusted_candidate",
                "persistent_tier_v01",
            ]
        ],
        on="family_id",
        how="left",
        validate="one_to_one",
    )

    def copy_statistics(
        matrix: np.ndarray,
        prefix: str,
    ) -> pd.DataFrame:
        present = (
            matrix > 0
        )
        present_count = present.sum(
            axis=1
        )
        single_count = (
            matrix == 1
        ).sum(
            axis=1
        )
        multi_count = (
            matrix > 1
        ).sum(
            axis=1
        )
        single_fraction = np.divide(
            single_count,
            present_count,
            out=np.zeros(
                len(
                    matrix
                ),
                dtype=float,
            ),
            where=(
                present_count > 0
            ),
        )

        return pd.DataFrame(
            {
                f"{prefix}_present_units": (
                    present_count
                ),
                f"{prefix}_single_copy_units": (
                    single_count
                ),
                f"{prefix}_multicopy_units": (
                    multi_count
                ),
                f"{prefix}_single_copy_fraction_among_present": (
                    single_fraction
                ),
                f"{prefix}_maximum_copy_number": (
                    matrix.max(
                        axis=1
                    )
                ),
            }
        )

    r263_copy = copy_statistics(
        r263_counts,
        "R263_HQMQ",
    )
    r78_copy = copy_statistics(
        r78_counts,
        "R78_HQMQ_representatives",
    )

    single_copy = pd.concat(
        [
            family[
                [
                    "family_id",
                    "family_source",
                    "persistent_tier_v01",
                    "tier_A_conservative_observed_persistent",
                    "tier_B_cross_cohort_adjusted_persistent",
                    "tier_C_model_adjusted_candidate",
                ]
            ].reset_index(
                drop=True
            ),
            r263_copy,
            r78_copy,
        ],
        axis=1,
    )
    single_copy[
        "stable_single_copy_ge95pct_both_cohorts"
    ] = (
        single_copy[
            "R263_HQMQ_single_copy_fraction_among_present"
        ].ge(
            0.95
        )
        & single_copy[
            "R78_HQMQ_representatives_single_copy_fraction_among_present"
        ].ge(
            0.95
        )
    )

    accumulation_tables = []
    curve_tables = []
    fit_tables = []

    for (
        cohort_id,
        matrix,
        seed_offset,
    ) in (
        (
            "R146_ALL_MEMBER_CLUSTER",
            cluster_matrix,
            0,
        ),
        (
            "R85_HQMQ_CLUSTER",
            hqmq_cluster_matrix,
            100000,
        ),
    ):
        (
            replicate_table,
            curve_table,
            fit_table,
        ) = accumulation_analysis(
            matrix=matrix,
            cohort_id=cohort_id,
            universe_masks=(
                universe_masks
            ),
            replicates=(
                args.replicates
            ),
            seed=(
                args.seed
                + seed_offset
            ),
        )
        accumulation_tables.append(
            replicate_table
        )
        curve_tables.append(
            curve_table
        )
        fit_tables.append(
            fit_table
        )

    accumulation_replicates = pd.concat(
        accumulation_tables,
        ignore_index=True,
    )
    accumulation_curves = pd.concat(
        curve_tables,
        ignore_index=True,
    )
    fit_replicates = pd.concat(
        fit_tables,
        ignore_index=True,
    )

    fit_summary_rows = []

    for (
        cohort_id,
        universe,
    ), group in fit_replicates.groupby(
        [
            "cohort_id",
            "universe",
        ],
        sort=False,
    ):
        unit_count = int(
            group[
                "unit_count"
            ].iloc[
                0
            ]
        )
        final_curve = accumulation_curves[
            accumulation_curves[
                "cohort_id"
            ].eq(
                cohort_id
            )
            & accumulation_curves[
                "universe"
            ].eq(
                universe
            )
            & accumulation_curves[
                "sampled_units"
            ].eq(
                unit_count
            )
        ].iloc[
            0
        ]

        gamma = group[
            "heaps_gamma_cumulative"
        ].to_numpy(
            dtype=float
        )
        alpha = group[
            "new_family_alpha"
        ].dropna().to_numpy(
            dtype=float
        )

        mean_curve = accumulation_curves[
            accumulation_curves[
                "cohort_id"
            ].eq(
                cohort_id
            )
            & accumulation_curves[
                "universe"
            ].eq(
                universe
            )
        ].sort_values(
            "sampled_units"
        )
        valid_new = (
            mean_curve[
                "sampled_units"
            ].ge(
                10
            )
            & mean_curve[
                "new_families_mean"
            ].gt(
                0
            )
        )

        mean_curve_alpha = float(
            -np.polyfit(
                np.log(
                    mean_curve.loc[
                        valid_new,
                        "sampled_units",
                    ]
                ),
                np.log(
                    mean_curve.loc[
                        valid_new,
                        "new_families_mean",
                    ]
                ),
                1,
            )[0]
        )

        fit_summary_rows.append(
            {
                "cohort_id": (
                    cohort_id
                ),
                "universe": (
                    universe
                ),
                "replicates": len(
                    group
                ),
                "unit_count": (
                    unit_count
                ),
                "heaps_gamma_median": float(
                    np.median(
                        gamma
                    )
                ),
                "heaps_gamma_q025": float(
                    np.quantile(
                        gamma,
                        0.025,
                    )
                ),
                "heaps_gamma_q975": float(
                    np.quantile(
                        gamma,
                        0.975,
                    )
                ),
                "new_family_alpha_median_replicates": float(
                    np.median(
                        alpha
                    )
                )
                if len(
                    alpha
                )
                else float(
                    "nan"
                ),
                "new_family_alpha_mean_curve": (
                    mean_curve_alpha
                ),
                "final_cumulative_families": int(
                    final_curve[
                        "cumulative_families_mean"
                    ]
                ),
                "mean_families_added_by_final_unit": float(
                    final_curve[
                        "new_families_mean"
                    ]
                ),
                "median_families_added_by_final_unit": float(
                    final_curve[
                        "new_families_median"
                    ]
                ),
                "final_strict_core_families": int(
                    final_curve[
                        "strict_core_families_mean"
                    ]
                ),
                "open_pangenome_signal_v01": bool(
                    (
                        np.quantile(
                            gamma,
                            0.025,
                        )
                        > 0.05
                    )
                    and (
                        final_curve[
                            "new_families_mean"
                        ]
                        > 1.0
                    )
                ),
            }
        )

    fit_summary = pd.DataFrame(
        fit_summary_rows
    )

    per_genome[
        "checkm2_completeness"
    ] = pd.to_numeric(
        per_genome[
            "checkm2_completeness"
        ],
        errors="raise",
    )
    per_genome[
        "families_present"
    ] = pd.to_numeric(
        per_genome[
            "families_present"
        ],
        errors="raise",
    )
    per_genome[
        "input_proteins"
    ] = pd.to_numeric(
        per_genome[
            "input_proteins"
        ],
        errors="raise",
    )
    per_genome[
        "assigned_fraction"
    ] = pd.to_numeric(
        per_genome[
            "assigned_fraction"
        ],
        errors="raise",
    )

    rho_families, p_families = (
        spearmanr(
            per_genome[
                "checkm2_completeness"
            ],
            per_genome[
                "families_present"
            ],
        )
    )
    rho_proteins, p_proteins = (
        spearmanr(
            per_genome[
                "checkm2_completeness"
            ],
            per_genome[
                "input_proteins"
            ],
        )
    )

    quality_summary = (
        per_genome.groupby(
            "quality_tier",
            dropna=False,
        )
        .agg(
            genomes=(
                "analysis_id",
                "size",
            ),
            completeness_median=(
                "checkm2_completeness",
                "median",
            ),
            protein_count_median=(
                "input_proteins",
                "median",
            ),
            families_present_median=(
                "families_present",
                "median",
            ),
            assigned_fraction_median=(
                "assigned_fraction",
                "median",
            ),
        )
        .reset_index()
    )

    output_root = (
        phase10a
        / "05_quality_aware_pangenome"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    prevalence_dir = (
        output_root
        / "01_prevalence"
    )
    adjusted_dir = (
        output_root
        / "02_completeness_adjusted"
    )
    openness_dir = (
        output_root
        / "03_openness"
    )
    single_copy_dir = (
        output_root
        / "04_single_copy"
    )
    summary_dir = (
        output_root
        / "05_summary"
    )

    for directory in (
        qa_dir,
        prevalence_dir,
        adjusted_dir,
        openness_dir,
        single_copy_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    write_tsv_gz(
        family,
        prevalence_dir
        / "family_quality_prevalence_summary_v01.tsv.gz",
    )
    pd.DataFrame(
        prevalence_rows
    ).to_csv(
        prevalence_dir
        / "prevalence_strata_counts_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(
        threshold_rows
    ).to_csv(
        prevalence_dir
        / "prevalence_threshold_counts_v01.tsv",
        sep="\t",
        index=False,
    )

    detection_table.to_csv(
        adjusted_dir
        / "cluster_core_detection_probabilities_v01.tsv",
        sep="\t",
        index=False,
    )
    write_tsv_gz(
        adjusted,
        adjusted_dir
        / "completeness_adjusted_cluster_prevalence_v01.tsv.gz",
    )

    tier_summary = pd.DataFrame(
        [
            {
                "persistent_set": (
                    "Tier_A_conservative_observed"
                ),
                "definition": (
                    "R85 HQ/MQ cluster prevalence >=0.95 "
                    "and R263 HQ/MQ genome prevalence >=0.95"
                ),
                "family_count": int(
                    tier_a.sum()
                ),
            },
            {
                "persistent_set": (
                    "Tier_B_cross_cohort_adjusted"
                ),
                "definition": (
                    "Tier C plus R85 and R263 observed "
                    "prevalence >=0.90"
                ),
                "family_count": int(
                    tier_b.sum()
                ),
            },
            {
                "persistent_set": (
                    "Tier_C_model_only_adjusted"
                ),
                "definition": (
                    "Completeness-adjusted cluster "
                    "prevalence MLE >=0.95"
                ),
                "family_count": int(
                    tier_c.sum()
                ),
            },
            {
                "persistent_set": (
                    "Adjusted_MLE95_lower95_ge90"
                ),
                "definition": (
                    "Adjusted prevalence MLE >=0.95 "
                    "and Wald lower 95% bound >=0.90"
                ),
                "family_count": int(
                    (
                        tier_c
                        & adjusted[
                            "adjusted_lower95_ge90"
                        ]
                    ).sum()
                ),
            },
        ]
    )
    tier_summary.to_csv(
        adjusted_dir
        / "persistent_family_tier_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    for name, mask in (
        (
            "TierA_conservative_observed_persistent_family_ids_v01.txt",
            tier_a,
        ),
        (
            "TierB_cross_cohort_adjusted_persistent_family_ids_v01.txt",
            tier_b,
        ),
        (
            "TierC_model_adjusted_candidate_family_ids_v01.txt",
            tier_c,
        ),
    ):
        (
            adjusted_dir
            / name
        ).write_text(
            "\n".join(
                adjusted.loc[
                    mask,
                    "family_id",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    model_description = """# Completeness-adjusted cluster prevalence model v01

For family f and ANI cluster c:

- latent biological presence follows Bernoulli(p_f);
- observed presence is detected with probability q_c;
- q_c = 1 - product_g(1 - completeness_g) across genomes
  belonging to cluster c;
- false-positive family detection is assumed negligible;
- the likelihood is:
  y_fc = 1: p_f q_c
  y_fc = 0: 1 - p_f q_c.

The maximum-likelihood estimate of p_f is used only as a
sensitivity analysis. Primary interpretation relies on concordance
between the observed HQ/MQ genome and HQ/MQ cluster cohorts.

Tier A is the most conservative observed set.
Tier B is the preferred expanded persistent set.
Tier C is model-dependent and must not be reported as a definitive
core without additional annotation and sensitivity checks.
"""

    (
        adjusted_dir
        / "completeness_adjusted_model_description_v01.md"
    ).write_text(
        model_description,
        encoding="utf-8",
    )

    write_tsv_gz(
        accumulation_replicates,
        openness_dir
        / "pangenome_accumulation_replicates_v01.tsv.gz",
    )
    accumulation_curves.to_csv(
        openness_dir
        / "pangenome_accumulation_curve_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    fit_replicates.to_csv(
        openness_dir
        / "heaps_fit_replicates_v01.tsv",
        sep="\t",
        index=False,
    )
    fit_summary.to_csv(
        openness_dir
        / "heaps_fit_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    single_copy.to_csv(
        single_copy_dir
        / "persistent_single_copy_family_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    stable_tier_b = (
        single_copy[
            "tier_B_cross_cohort_adjusted_persistent"
        ].astype(
            bool
        )
        & single_copy[
            "stable_single_copy_ge95pct_both_cohorts"
        ].astype(
            bool
        )
    )
    (
        single_copy_dir
        / "TierB_stable_single_copy_family_ids_v01.txt"
    ).write_text(
        "\n".join(
            single_copy.loc[
                stable_tier_b,
                "family_id",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    quality_summary.to_csv(
        summary_dir
        / "orthogroup_richness_by_quality_tier_v01.tsv",
        sep="\t",
        index=False,
    )

    correlation_table = pd.DataFrame(
        [
            {
                "comparison": (
                    "completeness_vs_families_present"
                ),
                "Spearman_rho": (
                    rho_families
                ),
                "p_value": (
                    p_families
                ),
                "n_genomes": len(
                    per_genome
                ),
            },
            {
                "comparison": (
                    "completeness_vs_input_proteins"
                ),
                "Spearman_rho": (
                    rho_proteins
                ),
                "p_value": (
                    p_proteins
                ),
                "n_genomes": len(
                    per_genome
                ),
            },
        ]
    )
    correlation_table.to_csv(
        summary_dir
        / "completeness_orthogroup_richness_correlations_v01.tsv",
        sep="\t",
        index=False,
    )

    short_metrics = [
        (
            "short_proteins",
            len(
                short
            ),
        ),
        (
            "families_with_any_short_protein",
            int(
                family[
                    "contains_short_protein"
                ].sum()
            ),
        ),
        (
            "short_only_families",
            int(
                family[
                    "short_only_family"
                ].sum()
            ),
        ),
        (
            "short_dominated_ge80pct_families",
            int(
                family[
                    "short_dominated_ge80pct"
                ].sum()
            ),
        ),
        (
            "assigned_short_dominated_ge80pct_families",
            int(
                (
                    family[
                        "family_source"
                    ].eq(
                        "orthofinder_assigned"
                    )
                    & family[
                        "short_dominated_ge80pct"
                    ]
                ).sum()
            ),
        ),
        (
            "unassigned_short_only_families",
            int(
                (
                    family[
                        "family_source"
                    ].eq(
                        "orthofinder_unassigned"
                    )
                    & family[
                        "short_only_family"
                    ]
                ).sum()
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "short_protein_family_QA_v01.tsv",
        short_metrics,
    )

    key_findings = [
        (
            "complete_family_universe",
            len(
                family
            ),
        ),
        (
            "assigned_orthogroups",
            int(
                universe_masks[
                    "assigned_orthogroups"
                ].sum()
            ),
        ),
        (
            "unassigned_singleton_families",
            int(
                (
                    family[
                        "family_source"
                    ]
                    == "orthofinder_unassigned"
                ).sum()
            ),
        ),
        (
            "Tier_A_conservative_persistent_families",
            int(
                tier_a.sum()
            ),
        ),
        (
            "Tier_B_cross_cohort_adjusted_persistent_families",
            int(
                tier_b.sum()
            ),
        ),
        (
            "Tier_C_model_adjusted_candidate_families",
            int(
                tier_c.sum()
            ),
        ),
        (
            "Tier_B_stable_single_copy_families",
            int(
                stable_tier_b.sum()
            ),
        ),
        (
            "completeness_vs_family_richness_Spearman_rho",
            float(
                rho_families
            ),
        ),
    ]

    primary_open = fit_summary[
        fit_summary[
            "cohort_id"
        ].eq(
            "R146_ALL_MEMBER_CLUSTER"
        )
        & fit_summary[
            "universe"
        ].eq(
            "assigned_non_short_dominated"
        )
    ].iloc[
        0
    ]

    key_findings.extend(
        [
            (
                "primary_assigned_non_short_heaps_gamma_median",
                primary_open[
                    "heaps_gamma_median"
                ],
            ),
            (
                "primary_assigned_non_short_heaps_gamma_q025",
                primary_open[
                    "heaps_gamma_q025"
                ],
            ),
            (
                "primary_assigned_non_short_heaps_gamma_q975",
                primary_open[
                    "heaps_gamma_q975"
                ],
            ),
            (
                "primary_assigned_non_short_mean_new_families_at_cluster146",
                primary_open[
                    "mean_families_added_by_final_unit"
                ],
            ),
            (
                "primary_open_pangenome_signal",
                primary_open[
                    "open_pangenome_signal_v01"
                ],
            ),
        ]
    )

    write_metrics(
        summary_dir
        / "phase10c_key_findings_v01.tsv",
        key_findings,
    )

    interpretation = """# Phase 10C interpretation framework v01

## Primary prevalence interpretation

Do not use the 447-genome raw soft-core count as the biological
core because family richness is strongly dependent on genome
completeness.

Report three nested persistent sets:

1. Tier A: conservative observed persistent families.
2. Tier B: preferred expanded persistent set supported by both
   observed high-quality cohorts and completeness adjustment.
3. Tier C: model-dependent candidates for sensitivity only.

## Pangenome openness

The primary openness estimate uses one observation per ANI99/AF50
cluster and the assigned, non-short-dominated family universe.

The complete family universe is retained as an upper-bound
sensitivity analysis because singleton and short-protein families
strongly influence the rare pangenome.

## MCR-state association analyses

Phase 10D should use:

- Tier B persistent families as the conserved background;
- assigned non-short-dominated accessory families as the primary
  association universe;
- ANI-cluster and species-tree controls;
- MCR-context representatives only for locus-neighbourhood
  interpretation, not ordinary family prevalence.
"""

    (
        summary_dir
        / "phase10c_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "input_genomes",
            EXPECTED[
                "genomes"
            ],
        ),
        (
            "input_proteins",
            EXPECTED[
                "proteins"
            ],
        ),
        (
            "complete_family_universe",
            len(
                family
            ),
        ),
        (
            "assigned_families",
            int(
                universe_masks[
                    "assigned_orthogroups"
                ].sum()
            ),
        ),
        (
            "unassigned_families",
            int(
                (
                    family[
                        "family_source"
                    ]
                    == "orthofinder_unassigned"
                ).sum()
            ),
        ),
        (
            "cluster_matrix_units",
            cluster_matrix.shape[
                1
            ],
        ),
        (
            "HQMQ_cluster_matrix_units",
            hqmq_cluster_matrix.shape[
                1
            ],
        ),
        (
            "short_proteins_mapped_to_families",
            len(
                short_family
            ),
        ),
        (
            "Tier_A_families",
            int(
                tier_a.sum()
            ),
        ),
        (
            "Tier_B_families",
            int(
                tier_b.sum()
            ),
        ),
        (
            "Tier_C_families",
            int(
                tier_c.sum()
            ),
        ),
        (
            "Tier_B_stable_single_copy_families",
            int(
                stable_tier_b.sum()
            ),
        ),
        (
            "accumulation_replicates_per_cohort",
            args.replicates,
        ),
        (
            "accumulation_seed",
            args.seed,
        ),
        (
            "completeness_family_richness_rho",
            rho_families,
        ),
    ]

    write_metrics(
        qa_dir
        / "phase10c_quality_aware_pangenome_QA_v01.tsv",
        qa_rows,
    )

    expected_checks = {
        "all_short_proteins_mapped": (
            len(
                short_family
            )
            == EXPECTED[
                "short_proteins"
            ]
        ),
        "family_ids_unique": (
            not family[
                "family_id"
            ].duplicated().any()
        ),
        "cluster_units_146": (
            cluster_matrix.shape[
                1
            ]
            == EXPECTED[
                "ANI_clusters"
            ]
        ),
        "HQMQ_cluster_units_85": (
            hqmq_cluster_matrix.shape[
                1
            ]
            == EXPECTED[
                "HQMQ_clusters"
            ]
        ),
        "persistent_tiers_nested": bool(
            np.all(
                ~tier_a
                | tier_b
            )
            and np.all(
                ~tier_b
                | tier_c
            )
        ),
        "Tier_A_nonempty": (
            tier_a.sum()
            > 0
        ),
        "Tier_B_nonempty": (
            tier_b.sum()
            > 0
        ),
        "stable_single_copy_set_nonempty": (
            stable_tier_b.sum()
            > 0
        ),
        "accumulation_outputs_complete": (
            not accumulation_curves.empty
            and not fit_summary.empty
        ),
        "completeness_bias_detected": (
            rho_families
            > 0.75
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
            in expected_checks.items()
        ]
    )
    check_table.to_csv(
        qa_dir
        / "phase10c_expected_checks_v01.tsv",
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
            "Phase 10C checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10C key findings:"
    )

    for metric, value in (
        key_findings
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\nShort-protein family QA:"
    )

    for metric, value in (
        short_metrics
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Quality-aware pangenome "
        "analysis completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
