#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import copy
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.optimize import linear_sum_assignment
from scipy.stats import (
    binomtest,
    fisher_exact,
    norm,
)
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests


EXPECTED = {
    "families": 17673,
    "assigned_families": 7782,
    "clusters": 146,
    "TierB": 683,
    "C452A_clusters": 3,
    "fusion_clusters": 2,
}

FORMAL_CONTRASTS = {
    "MCRII_PRESENT_vs_MCRI_ONLY": {
        "case_states": {
            "MCRI_AND_MCRII_DUAL",
            "MCRII_ONLY",
        },
        "control_states": {
            "MCRI_ONLY",
        },
        "formal": True,
        "minimum_minor_count": 3,
        "description": (
            "Any MCRII/MrtA-like McrA versus MCRI-only "
            "among clusters with resolved complete McrA states."
        ),
    },
    "DUAL_vs_MCRI_ONLY": {
        "case_states": {
            "MCRI_AND_MCRII_DUAL",
        },
        "control_states": {
            "MCRI_ONLY",
        },
        "formal": True,
        "minimum_minor_count": 3,
        "description": (
            "Dual MCRI+MCRII architecture versus MCRI-only."
        ),
    },
    "MCRII_ONLY_vs_MCRI_ONLY": {
        "case_states": {
            "MCRII_ONLY",
        },
        "control_states": {
            "MCRI_ONLY",
        },
        "formal": True,
        "minimum_minor_count": 3,
        "description": (
            "MCRII-only architecture versus MCRI-only."
        ),
    },
}

DESCRIPTIVE_CONTRASTS = {
    "C452A_vs_CANONICAL_MCRII": {
        "formal": False,
        "minimum_minor_count": 1,
        "description": (
            "Three C452A-bearing clusters versus canonical-Cys "
            "MCRII-positive clusters; exploratory only."
        ),
    },
    "MCRDG_FUSION_vs_OTHER_MCRII": {
        "formal": False,
        "minimum_minor_count": 1,
        "description": (
            "Two mcrDG-fusion clusters versus other "
            "MCRII-positive clusters; exploratory only."
        ),
    },
}

C452A_HAPLOTYPES = {
    "MCRA_HAP0021",
    "MCRA_HAP0025",
    "MCRA_HAP0054",
}

PREVALENCE_MIN_GLOBAL = 3
PHYLO_AXES = 5


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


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


def bh_adjust(
    p_values: np.ndarray,
) -> np.ndarray:
    output = np.full(
        len(
            p_values
        ),
        np.nan,
        dtype=float,
    )
    valid = np.isfinite(
        p_values
    )

    if valid.any():
        output[
            valid
        ] = multipletests(
            p_values[
                valid
            ],
            method="fdr_bh",
        )[1]

    return output


def pcoa_from_tree(
    tree: Phylo.BaseTree.Tree,
) -> tuple[
    list[str],
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    tips = [
        terminal.name
        for terminal
        in tree.get_terminals()
    ]
    n = len(
        tips
    )
    distances = np.zeros(
        (
            n,
            n,
        ),
        dtype=float,
    )

    for index in range(
        n
    ):
        for second in range(
            index + 1,
            n,
        ):
            distance = tree.distance(
                tips[
                    index
                ],
                tips[
                    second
                ],
            )
            distances[
                index,
                second,
            ] = distance
            distances[
                second,
                index,
            ] = distance

    centering = (
        np.eye(
            n
        )
        - np.ones(
            (
                n,
                n,
            )
        )
        / n
    )
    gram = (
        -0.5
        * centering
        @ np.square(
            distances
        )
        @ centering
    )
    eigenvalues, eigenvectors = (
        np.linalg.eigh(
            gram
        )
    )
    order = np.argsort(
        eigenvalues
    )[
        ::-1
    ]
    eigenvalues = eigenvalues[
        order
    ]
    eigenvectors = eigenvectors[
        :,
        order,
    ]
    positive = (
        eigenvalues
        > 1e-10
    )
    coordinates = (
        eigenvectors[
            :,
            positive,
        ]
        * np.sqrt(
            eigenvalues[
                positive
            ]
        )
    )

    return (
        tips,
        distances,
        eigenvalues[
            positive
        ],
        coordinates,
    )


def fitch_score(
    tree: Phylo.BaseTree.Tree,
    states: dict[
        str,
        int,
    ],
) -> int:
    score = 0

    def recurse(
        clade: Phylo.BaseTree.Clade,
    ) -> set[int]:
        nonlocal score

        if clade.is_terminal():
            return {
                int(
                    states[
                        clade.name
                    ]
                )
            }

        child_sets = [
            recurse(
                child
            )
            for child
            in clade.clades
        ]
        current = child_sets[
            0
        ]

        for child_set in child_sets[
            1:
        ]:
            intersection = (
                current
                & child_set
            )

            if intersection:
                current = (
                    intersection
                )
            else:
                current = (
                    current
                    | child_set
                )
                score += 1

        return current

    recurse(
        tree.root
    )
    return score


def trait_phylogenetic_signal(
    tree: Phylo.BaseTree.Tree,
    tip_order: list[str],
    selected_tip_names: list[str],
    outcome: np.ndarray,
    permutations: int,
    seed: int,
) -> dict[str, object]:
    selected = set(
        selected_tip_names
    )
    pruned = copy.deepcopy(tree)

    for tip in list(
        pruned.get_terminals()
    ):
        if tip.name not in selected:
            pruned.prune(
                tip
            )

    states = dict(
        zip(
            selected_tip_names,
            outcome.astype(
                int
            ),
        )
    )
    observed = fitch_score(
        pruned,
        states,
    )

    rng = np.random.default_rng(
        seed
    )
    permuted_scores = np.zeros(
        permutations,
        dtype=int,
    )

    for index in range(
        permutations
    ):
        permuted = rng.permutation(
            outcome
        )
        permuted_states = dict(
            zip(
                selected_tip_names,
                permuted.astype(
                    int
                ),
            )
        )
        permuted_scores[
            index
        ] = fitch_score(
            pruned,
            permuted_states,
        )

    lower_p = (
        1
        + int(
            np.count_nonzero(
                permuted_scores
                <= observed
            )
        )
    ) / (
        permutations
        + 1
    )

    return {
        "observed_Fitch_changes": (
            observed
        ),
        "permuted_changes_mean": float(
            permuted_scores.mean()
        ),
        "permuted_changes_median": float(
            np.median(
                permuted_scores
            )
        ),
        "permuted_changes_q025": float(
            np.quantile(
                permuted_scores,
                0.025,
            )
        ),
        "permuted_changes_q975": float(
            np.quantile(
                permuted_scores,
                0.975,
            )
        ),
        "phylogenetic_clustering_lower_tail_p": (
            lower_p
        ),
    }


def nearest_phylogenetic_matching(
    selected_clusters: pd.DataFrame,
    distance_lookup: dict[
        tuple[str, str],
        float,
    ],
) -> tuple[
    pd.DataFrame,
    list[
        tuple[int, int]
    ],
]:
    case_positions = np.flatnonzero(
        selected_clusters[
            "outcome"
        ].to_numpy(
            dtype=int
        )
        == 1
    )
    control_positions = np.flatnonzero(
        selected_clusters[
            "outcome"
        ].to_numpy(
            dtype=int
        )
        == 0
    )

    if len(
        case_positions
    ) > len(
        control_positions
    ):
        raise RuntimeError(
            "Unique-control matching requires "
            "cases <= controls"
        )

    maximum_distance = max(
        distance_lookup.values()
    )
    species_penalty = (
        maximum_distance
        * 5.0
    )
    costs = np.zeros(
        (
            len(
                case_positions
            ),
            len(
                control_positions
            ),
        ),
        dtype=float,
    )

    for case_index, case_position in enumerate(
        case_positions
    ):
        case_row = selected_clusters.iloc[
            case_position
        ]

        for control_index, control_position in enumerate(
            control_positions
        ):
            control_row = selected_clusters.iloc[
                control_position
            ]
            distance = distance_lookup[
                (
                    case_row[
                        "species_tree_tip"
                    ],
                    control_row[
                        "species_tree_tip"
                    ],
                )
            ]

            if (
                case_row[
                    "GTDB_species"
                ]
                != control_row[
                    "GTDB_species"
                ]
            ):
                distance += (
                    species_penalty
                )

            costs[
                case_index,
                control_index,
            ] = distance

    row_indices, column_indices = (
        linear_sum_assignment(
            costs
        )
    )
    pairs = []
    pair_rows = []

    for pair_number, (
        row_index,
        column_index,
    ) in enumerate(
        zip(
            row_indices,
            column_indices,
        ),
        start=1,
    ):
        case_position = int(
            case_positions[
                row_index
            ]
        )
        control_position = int(
            control_positions[
                column_index
            ]
        )
        case_row = selected_clusters.iloc[
            case_position
        ]
        control_row = selected_clusters.iloc[
            control_position
        ]
        raw_distance = distance_lookup[
            (
                case_row[
                    "species_tree_tip"
                ],
                control_row[
                    "species_tree_tip"
                ],
            )
        ]
        pairs.append(
            (
                case_position,
                control_position,
            )
        )
        pair_rows.append(
            {
                "pair_id": (
                    f"PAIR{pair_number:03d}"
                ),
                "case_cluster_id": (
                    case_row[
                        "cluster_id"
                    ]
                ),
                "case_species": (
                    case_row[
                        "GTDB_species"
                    ]
                ),
                "case_tip": (
                    case_row[
                        "species_tree_tip"
                    ]
                ),
                "control_cluster_id": (
                    control_row[
                        "cluster_id"
                    ]
                ),
                "control_species": (
                    control_row[
                        "GTDB_species"
                    ]
                ),
                "control_tip": (
                    control_row[
                        "species_tree_tip"
                    ]
                ),
                "same_GTDB_species": (
                    case_row[
                        "GTDB_species"
                    ]
                    == control_row[
                        "GTDB_species"
                    ]
                ),
                "patristic_distance": (
                    raw_distance
                ),
            }
        )

    return (
        pd.DataFrame(
            pair_rows
        ),
        pairs,
    )


def null_phylogenetic_score_test(
    family_matrix: np.ndarray,
    outcome: np.ndarray,
    covariates: np.ndarray,
    bootstraps: int,
    seed: int,
) -> dict[str, np.ndarray | float]:
    scaler = StandardScaler()
    scaled_covariates = (
        scaler.fit_transform(
            covariates
        )
        if covariates.shape[
            1
        ]
        else covariates
    )

    logistic = LogisticRegression(
        C=1.0,
        solver="lbfgs",
        max_iter=10000,
        random_state=seed,
    )
    logistic.fit(
        scaled_covariates,
        outcome,
    )
    probability = logistic.predict_proba(
        scaled_covariates
    )[
        :,
        1
    ]
    probability = np.clip(
        probability,
        1e-6,
        1.0 - 1e-6,
    )
    null_auc = float(
        roc_auc_score(
            outcome,
            probability,
        )
    )

    design = np.column_stack(
        [
            np.ones(
                len(
                    outcome
                )
            ),
            scaled_covariates,
        ]
    )
    weights = np.clip(
        probability
        * (
            1.0
            - probability
        ),
        1e-6,
        None,
    )

    weighted_information = (
        design.T
        @ (
            weights[
                :,
                None
            ]
            * design
        )
    )
    regularization = np.eye(
        weighted_information.shape[
            0
        ]
    ) * 1e-8
    inverse_information = np.linalg.pinv(
        weighted_information
        + regularization
    )
    cross = (
        design.T
        @ (
            weights[
                :,
                None
            ]
            * family_matrix
        )
    )
    residualized_families = (
        family_matrix
        - design
        @ (
            inverse_information
            @ cross
        )
    )
    variance = np.sum(
        weights[
            :,
            None
        ]
        * np.square(
            residualized_families
        ),
        axis=0,
    )
    score = (
        residualized_families.T
        @ (
            outcome
            - probability
        )
    )
    z_score = np.divide(
        score,
        np.sqrt(
            variance
        ),
        out=np.zeros_like(
            score,
            dtype=float,
        ),
        where=(
            variance
            > 1e-12
        ),
    )
    asymptotic_p = (
        2.0
        * norm.sf(
            np.abs(
                z_score
            )
        )
    )

    rng = np.random.default_rng(
        seed
    )
    exceed = np.zeros(
        family_matrix.shape[
            1
        ],
        dtype=np.int64,
    )
    max_exceed = np.zeros(
        family_matrix.shape[
            1
        ],
        dtype=np.int64,
    )
    case_count = int(
        outcome.sum()
    )
    log_odds = np.log(
        probability
        / (
            1.0
            - probability
        )
    )
    observed_abs = np.abs(
        z_score
    )
    batch_size = 100

    for start in range(
        0,
        bootstraps,
        batch_size,
    ):
        current = min(
            batch_size,
            bootstraps
            - start,
        )
        gumbel = rng.gumbel(
            size=(
                len(
                    outcome
                ),
                current,
            )
        )
        ranking = (
            log_odds[
                :,
                None
            ]
            + gumbel
        )
        top_indices = np.argpartition(
            ranking,
            -case_count,
            axis=0,
        )[
            -case_count:,
            :
        ]
        simulated = np.zeros(
            (
                len(
                    outcome
                ),
                current,
            ),
            dtype=float,
        )

        for column in range(
            current
        ):
            simulated[
                top_indices[
                    :,
                    column,
                ],
                column,
            ] = 1.0

        simulated_score = (
            residualized_families.T
            @ (
                simulated
                - probability[
                    :,
                    None
                ]
            )
        )
        simulated_z = np.divide(
            simulated_score,
            np.sqrt(
                variance
            )[
                :,
                None,
            ],
            out=np.zeros_like(
                simulated_score
            ),
            where=(
                variance[
                    :,
                    None,
                ]
                > 1e-12
            ),
        )
        simulated_abs = np.abs(
            simulated_z
        )
        exceed += np.sum(
            simulated_abs
            >= observed_abs[
                :,
                None
            ],
            axis=1,
        )
        maximum = simulated_abs.max(
            axis=0
        )
        max_exceed += np.sum(
            maximum[
                None,
                :
            ]
            >= observed_abs[
                :,
                None
            ],
            axis=1,
        )

    bootstrap_p = (
        exceed
        + 1
    ) / (
        bootstraps
        + 1
    )
    maxT_p = (
        max_exceed
        + 1
    ) / (
        bootstraps
        + 1
    )

    return {
        "probability": probability,
        "null_auc": null_auc,
        "null_effective_information": float(
            np.sum(
                weights
            )
        ),
        "z_score": z_score,
        "asymptotic_p": (
            asymptotic_p
        ),
        "bootstrap_p": (
            bootstrap_p
        ),
        "maxT_p": maxT_p,
    }


def mcr_family_annotation(
    protein_map: pd.DataFrame,
    mcra: pd.DataFrame,
    mcrabg: pd.DataFrame,
) -> pd.DataFrame:
    rows = []

    for protein in mcra[
        "protein_id"
    ]:
        if protein:
            rows.append(
                {
                    "protein_id": (
                        protein
                    ),
                    "MCR_subunit": (
                        "McrA"
                    ),
                }
            )

    columns = {
        "mcrA_protein_id": "McrA",
        "mcrB_protein_id": "McrB",
        "mcrG_protein_id": "McrG",
        "mcrDG_fusion_protein_id": (
            "McrDG_fusion"
        ),
    }

    for column, subunit in (
        columns.items()
    ):
        for protein in mcrabg[
            column
        ]:
            if protein:
                rows.append(
                    {
                        "protein_id": (
                            protein
                        ),
                        "MCR_subunit": (
                            subunit
                        ),
                    }
                )

    proteins = pd.DataFrame(
        rows
    ).drop_duplicates()

    mapped = proteins.merge(
        protein_map[
            [
                "protein_id",
                "family_id",
                "analysis_id",
            ]
        ],
        on="protein_id",
        how="left",
        validate="many_to_one",
    )

    if mapped[
        "family_id"
    ].eq("").any() or mapped[
        "family_id"
    ].isna().any():
        missing = mapped.loc[
            mapped[
                "family_id"
            ].eq("")
            | mapped[
                "family_id"
            ].isna(),
            "protein_id",
        ].head(
            10
        ).tolist()

        raise RuntimeError(
            "Some curated MCR proteins lack family "
            f"assignments: {missing}"
        )

    family_annotation = (
        mapped.groupby(
            "family_id"
        )
        .agg(
            MCR_subunits=(
                "MCR_subunit",
                lambda values: ";".join(
                    sorted(
                        set(
                            values
                        )
                    )
                ),
            ),
            curated_MCR_proteins=(
                "protein_id",
                "nunique",
            ),
            MCR_source_genomes=(
                "analysis_id",
                "nunique",
            ),
        )
        .reset_index()
    )
    family_annotation[
        "is_curated_MCR_family"
    ] = True

    return family_annotation


def association_for_contrast(
    contrast_id: str,
    specification: dict[str, object],
    cluster_table: pd.DataFrame,
    family_table: pd.DataFrame,
    presence: np.ndarray,
    family_ids: pd.Series,
    pcoa_columns: list[str],
    distance_lookup: dict[
        tuple[str, str],
        float,
    ],
    tree: Phylo.BaseTree.Tree,
    bootstraps: int,
    trait_permutations: int,
    seed: int,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, object],
]:
    if contrast_id in (
        FORMAL_CONTRASTS
    ):
        selected = cluster_table[
            cluster_table[
                "MCR_state_v01"
            ].isin(
                specification[
                    "case_states"
                ]
                | specification[
                    "control_states"
                ]
            )
        ].copy()
        selected[
            "outcome"
        ] = selected[
            "MCR_state_v01"
        ].isin(
            specification[
                "case_states"
            ]
        ).astype(
            int
        )

    elif contrast_id == (
        "C452A_vs_CANONICAL_MCRII"
    ):
        selected = cluster_table[
            cluster_table[
                "has_MCRII_MrtA_like_McrA_bool"
            ]
        ].copy()
        selected[
            "outcome"
        ] = selected[
            "is_C452A_cluster"
        ].astype(
            int
        )

    elif contrast_id == (
        "MCRDG_FUSION_vs_OTHER_MCRII"
    ):
        selected = cluster_table[
            cluster_table[
                "has_MCRII_MrtA_like_McrA_bool"
            ]
        ].copy()
        selected[
            "outcome"
        ] = selected[
            "has_mcrDG_fusion_bool"
        ].astype(
            int
        )

    else:
        raise ValueError(
            contrast_id
        )

    selected = selected.sort_values(
        "cluster_id"
    ).reset_index(
        drop=True
    )
    selected_columns = selected[
        "matrix_column_index"
    ].to_numpy(
        dtype=int
    )
    matrix = presence[
        :,
        selected_columns,
    ].T.astype(
        float
    )
    outcome = selected[
        "outcome"
    ].to_numpy(
        dtype=int
    )
    cases = int(
        outcome.sum()
    )
    controls = int(
        len(
            outcome
        )
        - cases
    )

    if cases == 0 or controls == 0:
        raise RuntimeError(
            f"Contrast lacks both states: "
            f"{contrast_id}"
        )

    case_count = matrix[
        outcome == 1,
        :
    ].sum(
        axis=0
    ).astype(
        int
    )
    control_count = matrix[
        outcome == 0,
        :
    ].sum(
        axis=0
    ).astype(
        int
    )
    total_count = (
        case_count
        + control_count
    )
    minor_count = np.minimum(
        total_count,
        len(
            outcome
        )
        - total_count,
    )

    base_universe = (
        family_table[
            "family_source"
        ].eq(
            "orthofinder_assigned"
        ).to_numpy()
        & (
            ~family_table[
                "short_dominated_ge80pct"
            ].astype(
                bool
            ).to_numpy()
        )
        & (
            ~family_table[
                "tier_B_cross_cohort_adjusted_persistent"
            ].astype(
                bool
            ).to_numpy()
        )
    )
    test_mask = (
        base_universe
        & (
            minor_count
            >= int(
                specification[
                    "minimum_minor_count"
                ]
            )
        )
    )

    # Curated MCR families are retained as positive controls even
    # when a prevalence filter would otherwise remove them.
    mcr_mask = family_table[
        "is_curated_MCR_family"
    ].astype(
        bool
    ).to_numpy()
    tested_or_control = (
        test_mask
        | mcr_mask
    )
    test_indices = np.flatnonzero(
        tested_or_control
    )
    tested_matrix = matrix[
        :,
        test_indices,
    ]

    fisher_p = np.ones(
        len(
            test_indices
        ),
        dtype=float,
    )
    odds_ratio = np.ones(
        len(
            test_indices
        ),
        dtype=float,
    )

    for local_index, family_index in enumerate(
        test_indices
    ):
        a = int(
            case_count[
                family_index
            ]
        )
        b = (
            cases
            - a
        )
        c = int(
            control_count[
                family_index
            ]
        )
        d = (
            controls
            - c
        )
        result = fisher_exact(
            [
                [
                    a,
                    b,
                ],
                [
                    c,
                    d,
                ],
            ],
            alternative="two-sided",
        )
        fisher_p[
            local_index
        ] = result.pvalue
        odds_ratio[
            local_index
        ] = (
            (
                a
                + 0.5
            )
            * (
                d
                + 0.5
            )
        ) / (
            (
                b
                + 0.5
            )
            * (
                c
                + 0.5
            )
        )

    fisher_q = bh_adjust(
        fisher_p
    )

    matched_pairs, pairs = (
        nearest_phylogenetic_matching(
            selected,
            distance_lookup,
        )
    )
    matched_pairs[
        "contrast_id"
    ] = (
        contrast_id
    )
    discordant_case_only = np.zeros(
        len(
            test_indices
        ),
        dtype=int,
    )
    discordant_control_only = np.zeros(
        len(
            test_indices
        ),
        dtype=int,
    )
    mcnemar_p = np.ones(
        len(
            test_indices
        ),
        dtype=float,
    )

    for local_index in range(
        len(
            test_indices
        )
    ):
        case_only = 0
        control_only = 0

        for case_position, control_position in (
            pairs
        ):
            case_present = int(
                tested_matrix[
                    case_position,
                    local_index,
                ]
            )
            control_present = int(
                tested_matrix[
                    control_position,
                    local_index,
                ]
            )

            if (
                case_present == 1
                and control_present == 0
            ):
                case_only += 1
            elif (
                case_present == 0
                and control_present == 1
            ):
                control_only += 1

        discordant_case_only[
            local_index
        ] = case_only
        discordant_control_only[
            local_index
        ] = control_only
        discordant = (
            case_only
            + control_only
        )

        if discordant:
            mcnemar_p[
                local_index
            ] = binomtest(
                case_only,
                discordant,
                p=0.5,
                alternative="two-sided",
            ).pvalue

    mcnemar_q = bh_adjust(
        mcnemar_p
    )

    score_z = np.full(
        len(
            test_indices
        ),
        np.nan,
    )
    score_p = np.full(
        len(
            test_indices
        ),
        np.nan,
    )
    score_bootstrap_p = np.full(
        len(
            test_indices
        ),
        np.nan,
    )
    score_bootstrap_q = np.full(
        len(
            test_indices
        ),
        np.nan,
    )
    score_maxT_p = np.full(
        len(
            test_indices
        ),
        np.nan,
    )
    null_auc = float(
        "nan"
    )
    null_information = float(
        "nan"
    )

    if bool(
        specification[
            "formal"
        ]
    ):
        covariates = selected[
            [
                *pcoa_columns,
                "log1p_cluster_size",
                "maximum_completeness",
            ]
        ].to_numpy(
            dtype=float
        )

        variable = np.std(
            covariates,
            axis=0,
        ) > 1e-12
        covariates = covariates[
            :,
            variable,
        ]

        formal_local = np.flatnonzero(
            test_mask[
                test_indices
            ]
        )

        if len(
            formal_local
        ):
            score_result = (
                null_phylogenetic_score_test(
                    family_matrix=(
                        tested_matrix[
                            :,
                            formal_local,
                        ]
                    ),
                    outcome=outcome,
                    covariates=(
                        covariates
                    ),
                    bootstraps=(
                        bootstraps
                    ),
                    seed=seed,
                )
            )
            null_auc = float(
                score_result[
                    "null_auc"
                ]
            )
            null_information = float(
                score_result[
                    "null_effective_information"
                ]
            )
            score_z[
                formal_local
            ] = score_result[
                "z_score"
            ]
            score_p[
                formal_local
            ] = score_result[
                "asymptotic_p"
            ]
            score_bootstrap_p[
                formal_local
            ] = score_result[
                "bootstrap_p"
            ]
            score_maxT_p[
                formal_local
            ] = score_result[
                "maxT_p"
            ]
            score_bootstrap_q[
                formal_local
            ] = bh_adjust(
                score_result[
                    "bootstrap_p"
                ]
            )

    association = family_table.iloc[
        test_indices
    ].copy().reset_index(
        drop=True
    )
    association[
        "contrast_id"
    ] = contrast_id
    association[
        "formal_inference"
    ] = bool(
        specification[
            "formal"
        ]
    )
    association[
        "analysis_clusters"
    ] = len(
        selected
    )
    association[
        "case_clusters"
    ] = cases
    association[
        "control_clusters"
    ] = controls
    association[
        "case_present"
    ] = case_count[
        test_indices
    ]
    association[
        "case_absent"
    ] = (
        cases
        - association[
            "case_present"
        ]
    )
    association[
        "control_present"
    ] = control_count[
        test_indices
    ]
    association[
        "control_absent"
    ] = (
        controls
        - association[
            "control_present"
        ]
    )
    association[
        "case_prevalence"
    ] = (
        association[
            "case_present"
        ]
        / cases
    )
    association[
        "control_prevalence"
    ] = (
        association[
            "control_present"
        ]
        / controls
    )
    association[
        "prevalence_difference"
    ] = (
        association[
            "case_prevalence"
        ]
        - association[
            "control_prevalence"
        ]
    )
    association[
        "haldane_odds_ratio"
    ] = odds_ratio
    association[
        "log2_odds_ratio"
    ] = np.log2(
        odds_ratio
    )
    association[
        "fisher_p"
    ] = fisher_p
    association[
        "fisher_q_BH"
    ] = fisher_q
    association[
        "matched_case_only_pairs"
    ] = (
        discordant_case_only
    )
    association[
        "matched_control_only_pairs"
    ] = (
        discordant_control_only
    )
    association[
        "matched_McNemar_p"
    ] = mcnemar_p
    association[
        "matched_McNemar_q_BH"
    ] = mcnemar_q
    association[
        "phylo_score_z"
    ] = score_z
    association[
        "phylo_score_asymptotic_p"
    ] = score_p
    association[
        "phylo_weighted_bootstrap_p"
    ] = score_bootstrap_p
    association[
        "phylo_weighted_bootstrap_q_BH"
    ] = score_bootstrap_q
    association[
        "phylo_maxT_FWER_p"
    ] = score_maxT_p
    association[
        "passes_primary_family_filter"
    ] = test_mask[
        test_indices
    ]

    tier = []

    for _, row in association.iterrows():
        if bool_value(
            row[
                "is_curated_MCR_family"
            ]
        ):
            current = (
                "MCR_locus_positive_control"
            )

        elif not bool(
            specification[
                "formal"
            ]
        ):
            if (
                abs(
                    float(
                        row[
                            "prevalence_difference"
                        ]
                    )
                )
                >= 0.67
                and float(
                    row[
                        "fisher_p"
                    ]
                )
                <= 0.10
            ):
                current = (
                    "exploratory_large_effect_pattern"
                )
            else:
                current = (
                    "descriptive_only"
                )

        elif (
            abs(
                float(
                    row[
                        "prevalence_difference"
                    ]
                )
            )
            >= 0.30
            and float(
                row[
                    "fisher_q_BH"
                ]
            )
            <= 0.05
            and np.isfinite(
                row[
                    "phylo_weighted_bootstrap_q_BH"
                ]
            )
            and float(
                row[
                    "phylo_weighted_bootstrap_q_BH"
                ]
            )
            <= 0.10
            and float(
                row[
                    "matched_McNemar_p"
                ]
            )
            <= 0.20
            and int(
                row[
                    "matched_case_only_pairs"
                ]
            )
            > int(
                row[
                    "matched_control_only_pairs"
                ]
            )
        ):
            current = (
                "Tier1_robust_phylogeny_supported"
            )

        elif (
            abs(
                float(
                    row[
                        "prevalence_difference"
                    ]
                )
            )
            >= 0.30
            and float(
                row[
                    "fisher_q_BH"
                ]
            )
            <= 0.05
            and np.isfinite(
                row[
                    "phylo_weighted_bootstrap_p"
                ]
            )
            and float(
                row[
                    "phylo_weighted_bootstrap_p"
                ]
            )
            <= 0.01
        ):
            current = (
                "Tier2_nominal_phylogeny_supported"
            )

        elif (
            abs(
                float(
                    row[
                        "prevalence_difference"
                    ]
                )
            )
            >= 0.50
            and float(
                row[
                    "fisher_q_BH"
                ]
            )
            <= 0.05
        ):
            current = (
                "Tier3_lineage_associated_only"
            )

        else:
            current = (
                "not_candidate"
            )

        tier.append(
            current
        )

    association[
        "candidate_tier_v01"
    ] = tier

    selected_tip_names = selected[
        "species_tree_tip"
    ].tolist()
    phylogenetic_signal = (
        trait_phylogenetic_signal(
            tree=tree,
            tip_order=(
                selected_tip_names
            ),
            selected_tip_names=(
                selected_tip_names
            ),
            outcome=outcome,
            permutations=(
                trait_permutations
            ),
            seed=(
                seed
                + 1000
            ),
        )
    )

    diagnostics = {
        "contrast_id": contrast_id,
        "formal_inference": bool(
            specification[
                "formal"
            ]
        ),
        "description": (
            specification[
                "description"
            ]
        ),
        "analysis_clusters": len(
            selected
        ),
        "case_clusters": cases,
        "control_clusters": controls,
        "tested_primary_families": int(
            test_mask.sum()
        ),
        "curated_MCR_positive_control_families": int(
            mcr_mask.sum()
        ),
        "null_phylogeny_covariate_AUC": (
            null_auc
        ),
        "null_effective_information": (
            null_information
        ),
        "matched_pairs": len(
            pairs
        ),
        "matched_same_species_pairs": int(
            matched_pairs[
                "same_GTDB_species"
            ].sum()
        ),
        "matched_median_patristic_distance": float(
            matched_pairs[
                "patristic_distance"
            ].median()
        ),
        "matched_maximum_patristic_distance": float(
            matched_pairs[
                "patristic_distance"
            ].max()
        ),
        **phylogenetic_signal,
        "Tier1_non_MCR_candidates": int(
            association[
                "candidate_tier_v01"
            ].eq(
                "Tier1_robust_phylogeny_supported"
            ).sum()
        ),
        "Tier2_nominal_non_MCR_candidates": int(
            association[
                "candidate_tier_v01"
            ].eq(
                "Tier2_nominal_phylogeny_supported"
            ).sum()
        ),
        "Tier3_lineage_associated_candidates": int(
            association[
                "candidate_tier_v01"
            ].eq(
                "Tier3_lineage_associated_only"
            ).sum()
        ),
        "exploratory_large_effect_patterns": int(
            association[
                "candidate_tier_v01"
            ].eq(
                "exploratory_large_effect_pattern"
            ).sum()
        ),
    }

    candidate = association[
        ~association[
            "candidate_tier_v01"
        ].eq(
            "not_candidate"
        )
        & ~association[
            "candidate_tier_v01"
        ].eq(
            "descriptive_only"
        )
    ].copy()

    pattern_rows = []

    if not candidate.empty:
        candidate_family_indices = [
            int(
                np.flatnonzero(
                    family_ids.eq(
                        family_id
                    ).to_numpy()
                )[
                    0
                ]
            )
            for family_id in candidate[
                "family_id"
            ]
        ]

        pattern_groups: dict[
            str,
            list[int],
        ] = defaultdict(
            list
        )

        for local_index, family_index in enumerate(
            candidate_family_indices
        ):
            pattern = (
                matrix[
                    :,
                    family_index,
                ]
                .astype(
                    np.uint8
                )
                .tobytes()
            )
            pattern_hash = hashlib.sha256(
                pattern
            ).hexdigest()[
                :16
            ]
            pattern_groups[
                pattern_hash
            ].append(
                local_index
            )

        for pattern_hash, local_indices in (
            pattern_groups.items()
        ):
            group = candidate.iloc[
                local_indices
            ]
            pattern_rows.append(
                {
                    "contrast_id": (
                        contrast_id
                    ),
                    "pattern_module_id": (
                        f"{contrast_id}__PATTERN_"
                        f"{pattern_hash}"
                    ),
                    "family_count": len(
                        group
                    ),
                    "family_ids": ";".join(
                        sorted(
                            group[
                                "family_id"
                            ]
                        )
                    ),
                    "candidate_tiers": ";".join(
                        sorted(
                            set(
                                group[
                                    "candidate_tier_v01"
                                ]
                            )
                        )
                    ),
                    "contains_curated_MCR_family": bool(
                        group[
                            "is_curated_MCR_family"
                        ].astype(
                            bool
                        ).any()
                    ),
                    "MCR_subunits": ";".join(
                        sorted(
                            {
                                value
                                for value in group[
                                    "MCR_subunits"
                                ]
                                if value
                            }
                        )
                    ),
                    "case_prevalence": float(
                        group[
                            "case_prevalence"
                        ].iloc[
                            0
                        ]
                    ),
                    "control_prevalence": float(
                        group[
                            "control_prevalence"
                        ].iloc[
                            0
                        ]
                    ),
                    "prevalence_difference": float(
                        group[
                            "prevalence_difference"
                        ].iloc[
                            0
                        ]
                    ),
                    "minimum_fisher_q": float(
                        group[
                            "fisher_q_BH"
                        ].min()
                    ),
                    "minimum_phylo_bootstrap_q": float(
                        group[
                            "phylo_weighted_bootstrap_q_BH"
                        ].min()
                    )
                    if group[
                        "phylo_weighted_bootstrap_q_BH"
                    ].notna().any()
                    else float(
                        "nan"
                    ),
                }
            )

    return (
        association,
        candidate,
        pd.DataFrame(
            pattern_rows
        ),
        diagnostics,
        matched_pairs,
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--bootstraps",
        type=int,
        default=2000,
    )
    parser.add_argument(
        "--trait-permutations",
        type=int,
        default=5000,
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

    base = (
        analysis
        / "20_rumen_pangenome"
    )
    cluster_state_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    )
    tree_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    )
    mcra_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )
    mcrabg_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrABG222_with_cluster_species_v01.tsv"
    )
    family_path = (
        base
        / "05_quality_aware_pangenome"
        / "01_prevalence"
        / "family_quality_prevalence_summary_v01.tsv.gz"
    )
    presence_path = (
        base
        / "04_orthogroups"
        / "02_family_matrices"
        / "R146_all_member_cluster_collapsed_presence_v01.tsv.gz"
    )
    protein_map_path = (
        base
        / "04_orthogroups"
        / "02_family_matrices"
        / "protein_to_family_map_v01.tsv.gz"
    )
    detection_path = (
        base
        / "05_quality_aware_pangenome"
        / "02_completeness_adjusted"
        / "cluster_core_detection_probabilities_v01.tsv"
    )
    manifest_path = (
        base
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    phase10c_qa_path = (
        base
        / "05_quality_aware_pangenome"
        / "00_QA"
        / "phase10c_quality_aware_pangenome_QA_v01.tsv"
    )

    required = [
        cluster_state_path,
        tree_path,
        mcra_path,
        mcrabg_path,
        family_path,
        presence_path,
        protein_map_path,
        detection_path,
        manifest_path,
        phase10c_qa_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    cluster_states = read_tsv(
        cluster_state_path,
        dtype=str,
    )
    family = read_tsv(
        family_path
    )
    presence_table = read_tsv(
        presence_path
    )
    protein_map = read_tsv(
        protein_map_path,
        dtype=str,
    )
    detection = read_tsv(
        detection_path
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    mcra = read_tsv(
        mcra_path,
        dtype=str,
    )
    mcrabg = read_tsv(
        mcrabg_path,
        dtype=str,
    )
    phase10c_qa = read_tsv(
        phase10c_qa_path,
        dtype=str,
    )

    qa_map = dict(
        zip(
            phase10c_qa[
                "metric"
            ],
            phase10c_qa[
                "value"
            ],
        )
    )

    frozen_checks = {
        "families": int(
            qa_map[
                "complete_family_universe"
            ]
        ),
        "assigned_families": int(
            qa_map[
                "assigned_families"
            ]
        ),
        "clusters": int(
            qa_map[
                "cluster_matrix_units"
            ]
        ),
        "TierB": int(
            qa_map[
                "Tier_B_families"
            ]
        ),
    }

    for key, expected in EXPECTED.items():
        if key in frozen_checks and (
            frozen_checks[
                key
            ]
            != expected
        ):
            raise SystemExit(
                f"Frozen Phase 10C value changed: "
                f"{key}"
            )

    if len(
        family
    ) != EXPECTED[
        "families"
    ]:
        raise SystemExit(
            "Family table no longer has 17,673 rows"
        )

    if len(
        cluster_states
    ) != EXPECTED[
        "clusters"
    ]:
        raise SystemExit(
            "Cluster-state table no longer has 146 rows"
        )

    if not presence_table[
        "family_id"
    ].equals(
        family[
            "family_id"
        ]
    ):
        raise SystemExit(
            "Family order differs between Phase 10B "
            "and Phase 10C tables"
        )

    cluster_columns = [
        column
        for column in presence_table.columns
        if column
        not in {
            "family_id",
            "family_source",
        }
    ]

    if len(
        cluster_columns
    ) != EXPECTED[
        "clusters"
    ]:
        raise SystemExit(
            "Cluster presence matrix no longer has "
            "146 cluster columns"
        )

    presence = presence_table[
        cluster_columns
    ].to_numpy(
        dtype=np.uint8,
        copy=True,
    )

    mcr_annotation = mcr_family_annotation(
        protein_map=protein_map,
        mcra=mcra,
        mcrabg=mcrabg,
    )
    family = family.merge(
        mcr_annotation,
        on="family_id",
        how="left",
        validate="one_to_one",
    )
    family[
        "is_curated_MCR_family"
    ] = family[
        "is_curated_MCR_family"
    ].map(
        bool_value
    )
    family[
        "MCR_subunits"
    ] = family[
        "MCR_subunits"
    ].fillna(
        ""
    )
    family[
        "curated_MCR_proteins"
    ] = family[
        "curated_MCR_proteins"
    ].fillna(
        0
    ).astype(
        int
    )
    family[
        "MCR_source_genomes"
    ] = family[
        "MCR_source_genomes"
    ].fillna(
        0
    ).astype(
        int
    )

    tree = Phylo.read(
        tree_path,
        "newick",
    )
    (
        tree_tips,
        distance_matrix,
        eigenvalues,
        coordinates,
    ) = pcoa_from_tree(
        tree
    )

    if len(
        tree_tips
    ) != EXPECTED[
        "clusters"
    ]:
        raise SystemExit(
            "Species tree no longer has 146 tips"
        )

    if set(
        tree_tips
    ) != set(
        cluster_states[
            "species_tree_tip"
        ]
    ):
        raise SystemExit(
            "Tree tips and cluster-state tips differ"
        )

    tip_position = {
        tip: index
        for index, tip
        in enumerate(
            tree_tips
        )
    }
    distance_lookup = {
        (
            first,
            second,
        ): float(
            distance_matrix[
                tip_position[
                    first
                ],
                tip_position[
                    second
                ],
            ]
        )
        for first in tree_tips
        for second in tree_tips
    }

    pcoa_count = min(
        PHYLO_AXES,
        coordinates.shape[
            1
        ],
    )
    coordinate_table = pd.DataFrame(
        {
            "species_tree_tip": (
                tree_tips
            ),
        }
    )

    for axis in range(
        pcoa_count
    ):
        coordinate_table[
            f"phylo_PCoA{axis + 1}"
        ] = coordinates[
            :,
            axis,
        ]

    cluster_table = cluster_states.merge(
        coordinate_table,
        on="species_tree_tip",
        how="left",
        validate="one_to_one",
    )
    cluster_table = cluster_table.merge(
        detection,
        on="cluster_id",
        how="left",
        validate="one_to_one",
    )

    if cluster_table[
        "maximum_completeness"
    ].isna().any():
        raise SystemExit(
            "Some clusters lack completeness diagnostics"
        )

    cluster_table[
        "cluster_size_numeric"
    ] = pd.to_numeric(
        cluster_table[
            "cluster_size"
        ],
        errors="raise",
    )
    cluster_table[
        "log1p_cluster_size"
    ] = np.log1p(
        cluster_table[
            "cluster_size_numeric"
        ]
    )
    cluster_table[
        "maximum_completeness"
    ] = pd.to_numeric(
        cluster_table[
            "maximum_completeness"
        ],
        errors="raise",
    )
    cluster_table[
        "has_MCRII_MrtA_like_McrA_bool"
    ] = cluster_table[
        "has_MCRII_MrtA_like_McrA"
    ].map(
        bool_value
    )
    cluster_table[
        "has_mcrDG_fusion_bool"
    ] = cluster_table[
        "has_mcrDG_fusion"
    ].map(
        bool_value
    )
    cluster_table[
        "is_C452A_cluster"
    ] = cluster_table[
        "primary_MCRII_McrA_haplotype"
    ].isin(
        C452A_HAPLOTYPES
    )

    if int(
        cluster_table[
            "is_C452A_cluster"
        ].sum()
    ) != EXPECTED[
        "C452A_clusters"
    ]:
        raise SystemExit(
            "Expected three C452A clusters"
        )

    if int(
        cluster_table[
            "has_mcrDG_fusion_bool"
        ].sum()
    ) != EXPECTED[
        "fusion_clusters"
    ]:
        raise SystemExit(
            "Expected two mcrDG-fusion clusters"
        )

    matrix_index = {
        cluster_id: index
        for index, cluster_id
        in enumerate(
            cluster_columns
        )
    }
    cluster_table[
        "matrix_column_index"
    ] = cluster_table[
        "cluster_id"
    ].map(
        matrix_index
    )

    if cluster_table[
        "matrix_column_index"
    ].isna().any():
        raise SystemExit(
            "Some cluster-state rows lack matrix columns"
        )

    cluster_table[
        "matrix_column_index"
    ] = cluster_table[
        "matrix_column_index"
    ].astype(
        int
    )

    output_root = (
        base
        / "06_MCR_state_family_association"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    design_dir = (
        output_root
        / "01_design"
    )
    association_dir = (
        output_root
        / "02_associations"
    )
    candidate_dir = (
        output_root
        / "03_candidates"
    )
    summary_dir = (
        output_root
        / "04_summary"
    )

    for directory in (
        qa_dir,
        design_dir,
        association_dir,
        candidate_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    family[
        [
            "family_id",
            "is_curated_MCR_family",
            "MCR_subunits",
            "curated_MCR_proteins",
            "MCR_source_genomes",
        ]
    ].to_csv(
        design_dir
        / "curated_MCR_family_map_v01.tsv",
        sep="\t",
        index=False,
    )
    cluster_table.to_csv(
        design_dir
        / "cluster_trait_phylogenetic_covariates_v01.tsv",
        sep="\t",
        index=False,
    )

    eigenvalue_table = pd.DataFrame(
        {
            "axis": np.arange(
                1,
                len(
                    eigenvalues
                )
                + 1,
            ),
            "eigenvalue": (
                eigenvalues
            ),
            "variance_fraction": (
                eigenvalues
                / eigenvalues.sum()
            ),
            "cumulative_variance_fraction": (
                np.cumsum(
                    eigenvalues
                )
                / eigenvalues.sum()
            ),
        }
    )
    eigenvalue_table.to_csv(
        design_dir
        / "species_tree_PCoA_eigenvalues_v01.tsv",
        sep="\t",
        index=False,
    )

    contrasts = {
        **FORMAL_CONTRASTS,
        **DESCRIPTIVE_CONTRASTS,
    }
    contrast_registry = []
    diagnostics_rows = []
    all_candidates = []
    all_patterns = []
    all_pairs = []

    pcoa_columns = [
        f"phylo_PCoA{axis + 1}"
        for axis in range(
            pcoa_count
        )
    ]

    for contrast_number, (
        contrast_id,
        specification,
    ) in enumerate(
        contrasts.items(),
        start=1,
    ):
        print(
            f"[INFO] Running contrast: "
            f"{contrast_id}"
        )

        (
            association,
            candidate,
            patterns,
            diagnostics,
            matched_pairs,
        ) = association_for_contrast(
            contrast_id=(
                contrast_id
            ),
            specification=(
                specification
            ),
            cluster_table=(
                cluster_table
            ),
            family_table=(
                family
            ),
            presence=presence,
            family_ids=family[
                "family_id"
            ],
            pcoa_columns=(
                pcoa_columns
            ),
            distance_lookup=(
                distance_lookup
            ),
            tree=tree,
            bootstraps=(
                args.bootstraps
            ),
            trait_permutations=(
                args.trait_permutations
            ),
            seed=(
                args.seed
                + contrast_number
                * 10000
            ),
        )

        write_tsv_gz(
            association.sort_values(
                [
                    "candidate_tier_v01",
                    "fisher_q_BH",
                    "phylo_weighted_bootstrap_q_BH",
                    "family_id",
                ],
                na_position="last",
            ),
            association_dir
            / f"{contrast_id}_family_associations_v01.tsv.gz",
        )

        if not candidate.empty:
            all_candidates.append(
                candidate
            )

        if not patterns.empty:
            all_patterns.append(
                patterns
            )

        all_pairs.append(
            matched_pairs
        )
        diagnostics_rows.append(
            diagnostics
        )
        contrast_registry.append(
            {
                "contrast_order": (
                    contrast_number
                ),
                "contrast_id": (
                    contrast_id
                ),
                "formal_inference": (
                    specification[
                        "formal"
                    ]
                ),
                "description": (
                    specification[
                        "description"
                    ]
                ),
                "minimum_minor_count": (
                    specification[
                        "minimum_minor_count"
                    ]
                ),
                "case_clusters": (
                    diagnostics[
                        "case_clusters"
                    ]
                ),
                "control_clusters": (
                    diagnostics[
                        "control_clusters"
                    ]
                ),
            }
        )

    pd.DataFrame(
        contrast_registry
    ).to_csv(
        design_dir
        / "contrast_registry_v01.tsv",
        sep="\t",
        index=False,
    )
    diagnostics_table = pd.DataFrame(
        diagnostics_rows
    )
    diagnostics_table.to_csv(
        summary_dir
        / "contrast_phylogenetic_diagnostics_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.concat(
        all_pairs,
        ignore_index=True,
    ).to_csv(
        design_dir
        / "phylogenetic_matched_pairs_all_contrasts_v01.tsv",
        sep="\t",
        index=False,
    )

    if all_candidates:
        candidate_table = pd.concat(
            all_candidates,
            ignore_index=True,
        )
    else:
        candidate_table = pd.DataFrame()

    if all_patterns:
        pattern_table = pd.concat(
            all_patterns,
            ignore_index=True,
        )
    else:
        pattern_table = pd.DataFrame()

    candidate_table.to_csv(
        candidate_dir
        / "MCR_state_candidate_families_v01.tsv",
        sep="\t",
        index=False,
    )
    pattern_table.to_csv(
        candidate_dir
        / "MCR_state_candidate_presence_pattern_modules_v01.tsv",
        sep="\t",
        index=False,
    )

    tier_counts = (
        candidate_table.groupby(
            [
                "contrast_id",
                "candidate_tier_v01",
            ],
            dropna=False,
        )
        .size()
        .reset_index(
            name="family_count"
        )
        if not candidate_table.empty
        else pd.DataFrame(
            columns=[
                "contrast_id",
                "candidate_tier_v01",
                "family_count",
            ]
        )
    )
    tier_counts.to_csv(
        candidate_dir
        / "candidate_tier_counts_by_contrast_v01.tsv",
        sep="\t",
        index=False,
    )

    key_rows = []

    for _, row in (
        diagnostics_table.iterrows()
    ):
        contrast_id = row[
            "contrast_id"
        ]

        for metric in (
            "case_clusters",
            "control_clusters",
            "tested_primary_families",
            "observed_Fitch_changes",
            "phylogenetic_clustering_lower_tail_p",
            "null_phylogeny_covariate_AUC",
            "matched_same_species_pairs",
            "matched_median_patristic_distance",
            "Tier1_non_MCR_candidates",
            "Tier2_nominal_non_MCR_candidates",
            "Tier3_lineage_associated_candidates",
            "exploratory_large_effect_patterns",
        ):
            key_rows.append(
                {
                    "contrast_id": (
                        contrast_id
                    ),
                    "metric": metric,
                    "value": row[
                        metric
                    ],
                }
            )

    pd.DataFrame(
        key_rows
    ).to_csv(
        summary_dir
        / "phase10d_key_findings_v01.tsv",
        sep="\t",
        index=False,
    )

    interpretation = """# Phase 10D interpretation framework v01

## What qualifies as an MCR-associated family

A large unadjusted prevalence difference is not sufficient.
Families are classified as:

- `MCR_locus_positive_control`: the family directly contains a
  curated McrA, McrB, McrG or McrDG-fusion protein.
- `Tier1_robust_phylogeny_supported`: supported by Fisher/BH,
  tree-PC weighted bootstrap and nearest-neighbour matching.
- `Tier2_phylogeny_supported`: supported by Fisher/BH and the
  tree-PC bootstrap, but not the strict matched-pair criterion.
- `Tier3_lineage_associated_only`: strongly enriched before
  phylogenetic correction but not robust after population-structure
  control. These are lineage markers, not established coevolving
  modules.
- `exploratory_large_effect`: used only for C452A and mcrDG
  fusion contrasts with three or two positive ANI clusters.

## Formal contrasts

The formal genome-wide contrasts are:

1. any MCRII/MrtA-like state versus MCRI-only;
2. dual MCRI+MCRII versus MCRI-only;
3. MCRII-only versus MCRI-only.

Clusters with no MCR signal, only other MCR subunits, or fragmented
McrA are excluded to avoid completeness-driven phenotype error.

## Exploratory contrasts

C452A and mcrDG-fusion contrasts are descriptive because they have
only three and two positive ANI clusters. Their results can identify
locus-neighbourhood candidates for Phase 10E, but cannot support
genome-wide causal or coevolution claims.

## Next step

Phase 10E should functionally annotate the candidate families,
inspect their physical neighbourhoods and distinguish:

- direct MCR-locus genes;
- linked syntenic passengers;
- broader energy-metabolism modules;
- deep lineage markers;
- repeated independent MCR-associated modules.
"""

    (
        summary_dir
        / "phase10d_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    formal_diagnostics = diagnostics_table[
        diagnostics_table[
            "formal_inference"
        ].astype(
            bool
        )
    ]
    qa_rows = [
        (
            "input_families",
            len(
                family
            ),
        ),
        (
            "assigned_families",
            int(
                family[
                    "family_source"
                ].eq(
                    "orthofinder_assigned"
                ).sum()
            ),
        ),
        (
            "cluster_units",
            len(
                cluster_table
            ),
        ),
        (
            "phylogenetic_PCoA_axes_used",
            pcoa_count,
        ),
        (
            "curated_MCR_families",
            int(
                family[
                    "is_curated_MCR_family"
                ].sum()
            ),
        ),
        (
            "formal_contrasts",
            len(
                FORMAL_CONTRASTS
            ),
        ),
        (
            "exploratory_contrasts",
            len(
                DESCRIPTIVE_CONTRASTS
            ),
        ),
        (
            "bootstraps_per_formal_contrast",
            args.bootstraps,
        ),
        (
            "trait_permutations_per_contrast",
            args.trait_permutations,
        ),
        (
            "candidate_rows",
            len(
                candidate_table
            ),
        ),
        (
            "candidate_pattern_modules",
            len(
                pattern_table
            ),
        ),
        (
            "all_formal_null_AUC_finite",
            formal_diagnostics[
                "null_phylogeny_covariate_AUC"
            ].notna().all(),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10d_MCR_family_association_QA_v01.tsv",
        qa_rows,
    )

    expected_checks = {
        "family_count_17673": (
            len(
                family
            )
            == EXPECTED[
                "families"
            ]
        ),
        "cluster_count_146": (
            len(
                cluster_table
            )
            == EXPECTED[
                "clusters"
            ]
        ),
        "C452A_clusters_3": (
            int(
                cluster_table[
                    "is_C452A_cluster"
                ].sum()
            )
            == EXPECTED[
                "C452A_clusters"
            ]
        ),
        "fusion_clusters_2": (
            int(
                cluster_table[
                    "has_mcrDG_fusion_bool"
                ].sum()
            )
            == EXPECTED[
                "fusion_clusters"
            ]
        ),
        "MCR_positive_control_families_nonempty": (
            int(
                family[
                    "is_curated_MCR_family"
                ].sum()
            )
            > 0
        ),
        "all_contrasts_completed": (
            len(
                diagnostics_table
            )
            == (
                len(
                    FORMAL_CONTRASTS
                )
                + len(
                    DESCRIPTIVE_CONTRASTS
                )
            )
        ),
        "formal_score_tests_completed": (
            formal_diagnostics[
                "null_phylogeny_covariate_AUC"
            ].notna().all()
        ),
        "matched_pairs_completed": (
            diagnostics_table[
                "matched_pairs"
            ].gt(
                0
            ).all()
        ),
        "candidate_tiers_do_not_treat_descriptive_as_formal": (
            not candidate_table[
                (
                    ~candidate_table[
                        "formal_inference"
                    ].astype(
                        bool
                    )
                )
                & candidate_table[
                    "candidate_tier_v01"
                ].isin(
                    [
                        "Tier1_robust_phylogeny_supported",
                        "Tier2_nominal_phylogeny_supported",
                        "Tier3_lineage_associated_only",
                    ]
                )
            ].shape[
                0
            ]
        )
        if not candidate_table.empty
        else True,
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
        / "phase10d_expected_checks_v01.tsv",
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
            "Phase 10D checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "\nPhase 10D contrast diagnostics:"
    )
    display_columns = [
        "contrast_id",
        "case_clusters",
        "control_clusters",
        "tested_primary_families",
        "observed_Fitch_changes",
        "phylogenetic_clustering_lower_tail_p",
        "null_phylogeny_covariate_AUC",
        "Tier1_non_MCR_candidates",
        "Tier2_nominal_non_MCR_candidates",
        "Tier3_lineage_associated_candidates",
        "exploratory_large_effect_patterns",
    ]
    print(
        diagnostics_table[
            display_columns
        ].to_string(
            index=False
        )
    )

    print(
        "\n[DONE] Phylogeny-controlled "
        "MCR-state family association completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
