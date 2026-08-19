#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import csv
import itertools
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import (
    fisher_exact,
    spearmanr,
)


def read_tsv(
    path: Path,
    dtype: object | None = None,
    index_col: int | None = None,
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
        index_col=index_col,
    )


def bool_value(
    value: object,
) -> bool:
    return str(
        value
    ).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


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
    values: pd.Series,
) -> np.ndarray:
    p = pd.to_numeric(
        values,
        errors="coerce",
    ).to_numpy(
        dtype=float
    )
    output = np.full(
        len(
            p
        ),
        np.nan,
    )
    valid = np.isfinite(
        p
    )

    if not valid.any():
        return output

    current = p[
        valid
    ]
    order = np.argsort(
        current,
        kind="mergesort",
    )
    ranked = current[
        order
    ]
    n = len(
        ranked
    )
    adjusted = (
        ranked
        * n
        / np.arange(
            1,
            n + 1,
            dtype=float,
        )
    )
    adjusted = np.minimum.accumulate(
        adjusted[
            ::-1
        ]
    )[
        ::-1
    ]
    adjusted = np.clip(
        adjusted,
        0.0,
        1.0,
    )
    restored = np.empty_like(
        adjusted
    )
    restored[
        order
    ] = adjusted
    output[
        valid
    ] = restored

    return output


def prune_and_rename_species_tree(
    tree: Phylo.BaseTree.Tree,
    registry: pd.DataFrame,
) -> Phylo.BaseTree.Tree:
    result = copy.deepcopy(
        tree
    )
    tip_to_cluster = dict(
        zip(
            registry[
                "species_tree_tip"
            ],
            registry[
                "cluster_id"
            ],
        )
    )
    keep = set(
        tip_to_cluster
    )

    for tip in list(
        result.get_terminals()
    ):
        if tip.name not in keep:
            result.prune(
                tip
            )

    for tip in result.get_terminals():
        tip.name = tip_to_cluster[
            tip.name
        ]

    return result


def fitch_score(
    tree: Phylo.BaseTree.Tree,
    positive_tips: set[str],
) -> int:
    score = 0

    def recurse(
        clade: Phylo.BaseTree.Clade,
    ) -> set[int]:
        nonlocal score

        if clade.is_terminal():
            return {
                1
                if clade.name
                in positive_tips
                else 0
            }

        child_sets = [
            recurse(
                child
            )
            for child in clade.clades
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


def positive_islands(
    tree: Phylo.BaseTree.Tree,
    positive_tips: set[str],
) -> list[
    list[str]
]:
    islands = []

    def recurse(
        clade: Phylo.BaseTree.Clade,
        parent_positive: bool,
    ) -> bool:
        descendants = [
            tip.name
            for tip in clade.get_terminals()
        ]
        all_positive = bool(
            descendants
        ) and all(
            tip in positive_tips
            for tip in descendants
        )

        if (
            all_positive
            and not parent_positive
        ):
            islands.append(
                descendants
            )
            return True

        for child in clade.clades:
            recurse(
                child,
                all_positive,
            )

        return all_positive

    recurse(
        tree.root,
        False,
    )

    return islands


def trait_summary(
    tree: Phylo.BaseTree.Tree,
    positive_tips: set[str],
) -> dict[str, object]:
    all_tips = {
        tip.name
        for tip in tree.get_terminals()
    }

    if not positive_tips.issubset(
        all_tips
    ):
        raise RuntimeError(
            "Positive tips are absent from the tree"
        )

    mrca = tree.common_ancestor(
        list(
            positive_tips
        )
    )
    descendants = {
        tip.name
        for tip in mrca.get_terminals()
    }
    islands = positive_islands(
        tree,
        positive_tips,
    )

    return {
        "tree_tips": len(
            all_tips
        ),
        "positive_tips": len(
            positive_tips
        ),
        "Fitch_minimum_changes": (
            fitch_score(
                tree,
                positive_tips,
            )
        ),
        "MRCA_descendant_tips": len(
            descendants
        ),
        "MRCA_positive_purity": (
            len(
                descendants
                & positive_tips
            )
            / len(
                descendants
            )
        ),
        "Dollo_one_gain_implied_losses": len(
            descendants
            - positive_tips
        ),
        "positive_islands": len(
            islands
        ),
        "largest_positive_island": max(
            [
                len(
                    island
                )
                for island in islands
            ],
            default=0,
        ),
        "positive_island_sets": ";".join(
            ",".join(
                sorted(
                    island
                )
            )
            for island in islands
        ),
    }


def exact_trait_clustering_p(
    tree: Phylo.BaseTree.Tree,
    positive_tips: set[str],
) -> dict[str, object]:
    tips = sorted(
        tip.name
        for tip in tree.get_terminals()
    )
    positive_count = len(
        positive_tips
    )
    observed = fitch_score(
        tree,
        positive_tips,
    )
    score_counts = Counter()
    lower = 0
    total = 0

    for combination in itertools.combinations(
        tips,
        positive_count,
    ):
        score = fitch_score(
            tree,
            set(
                combination
            ),
        )
        score_counts[
            score
        ] += 1
        total += 1

        if score <= observed:
            lower += 1

    return {
        "observed_Fitch_changes": (
            observed
        ),
        "exact_combinations": (
            total
        ),
        "exact_lower_tail_p": (
            lower
            / total
        ),
        "null_score_mean": (
            sum(
                score
                * count
                for score, count
                in score_counts.items()
            )
            / total
        ),
        "null_score_median": (
            float(
                np.median(
                    np.repeat(
                        list(
                            score_counts.keys()
                        ),
                        list(
                            score_counts.values()
                        ),
                    )
                )
            )
        ),
        "null_score_distribution": (
            ";".join(
                f"{score}:{score_counts[score]}"
                for score in sorted(
                    score_counts
                )
            )
        ),
    }


def unrooted_splits(
    tree: Phylo.BaseTree.Tree,
) -> set[frozenset[str]]:
    tips = {
        tip.name
        for tip in tree.get_terminals()
    }
    splits = set()

    for clade in tree.find_clades(
        order="preorder"
    ):
        if (
            clade is tree.root
            or clade.is_terminal()
        ):
            continue

        side = {
            tip.name
            for tip in clade.get_terminals()
        }
        other = (
            tips
            - side
        )

        if (
            len(
                side
            )
            < 2
            or len(
                other
            )
            < 2
        ):
            continue

        if len(
            side
        ) < len(
            other
        ):
            canonical = side
        elif len(
            other
        ) < len(
            side
        ):
            canonical = other
        else:
            canonical = min(
                [
                    side,
                    other,
                ],
                key=lambda values: tuple(
                    sorted(
                        values
                    )
                ),
            )

        splits.add(
            frozenset(
                canonical
            )
        )

    return splits


def normalized_rf(
    first: Phylo.BaseTree.Tree,
    second: Phylo.BaseTree.Tree,
) -> dict[str, object]:
    first_splits = unrooted_splits(
        first
    )
    second_splits = unrooted_splits(
        second
    )
    symmetric = (
        first_splits
        ^ second_splits
    )
    denominator = (
        len(
            first_splits
        )
        + len(
            second_splits
        )
    )

    return {
        "tree1_splits": len(
            first_splits
        ),
        "tree2_splits": len(
            second_splits
        ),
        "shared_splits": len(
            first_splits
            & second_splits
        ),
        "RF_symmetric_difference": len(
            symmetric
        ),
        "normalized_RF": (
            len(
                symmetric
            )
            / denominator
            if denominator
            else 0.0
        ),
    }


def prune_tree(
    tree: Phylo.BaseTree.Tree,
    tips: set[str],
) -> Phylo.BaseTree.Tree:
    result = copy.deepcopy(
        tree
    )

    for tip in list(
        result.get_terminals()
    ):
        if tip.name not in tips:
            result.prune(
                tip
            )

    return result


def patristic_matrix(
    tree: Phylo.BaseTree.Tree,
    order: list[str],
) -> pd.DataFrame:
    matrix = np.zeros(
        (
            len(
                order
            ),
            len(
                order
            ),
        ),
        dtype=float,
    )

    for first in range(
        len(
            order
        )
    ):
        for second in range(
            first + 1,
            len(
                order
            ),
        ):
            distance = tree.distance(
                order[
                    first
                ],
                order[
                    second
                ],
            )
            matrix[
                first,
                second,
            ] = distance
            matrix[
                second,
                first,
            ] = distance

    return pd.DataFrame(
        matrix,
        index=order,
        columns=order,
    )


def upper_triangle(
    matrix: pd.DataFrame,
    order: list[str],
) -> np.ndarray:
    array = matrix.loc[
        order,
        order,
    ].to_numpy(
        dtype=float
    )
    indices = np.triu_indices(
        len(
            order
        ),
        k=1,
    )

    return array[
        indices
    ]


def exact_distance_permutation(
    first: pd.DataFrame,
    second: pd.DataFrame,
    order: list[str],
) -> dict[str, object]:
    first_vector = upper_triangle(
        first,
        order,
    )
    second_vector = upper_triangle(
        second,
        order,
    )
    observed = spearmanr(
        first_vector,
        second_vector,
    ).statistic
    exceed = 0
    total = 0

    for permuted in itertools.permutations(
        order
    ):
        current = upper_triangle(
            second,
            list(
                permuted
            ),
        )
        statistic = spearmanr(
            first_vector,
            current,
        ).statistic
        total += 1

        if (
            np.isfinite(
                statistic
            )
            and abs(
                statistic
            )
            >= abs(
                observed
            )
        ):
            exceed += 1

    return {
        "Spearman_rho": float(
            observed
        ),
        "exact_permutations": (
            total
        ),
        "exact_two_sided_p": (
            exceed
            / total
        ),
    }


def parse_support(
    clade: Phylo.BaseTree.Clade,
) -> tuple[
    float | None,
    float | None,
]:
    text = str(
        clade.name
        or ""
    )

    if "/" not in text:
        return (
            None,
            None,
        )

    first, second = text.split(
        "/",
        1,
    )

    try:
        sh_alrt = float(
            first
        )
    except ValueError:
        sh_alrt = None

    try:
        ultrafast = float(
            second
        )
    except ValueError:
        ultrafast = None

    return (
        sh_alrt,
        ultrafast,
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    base = (
        analysis
        / "20_rumen_pangenome"
        / "11_MCRII_locus_transfer"
    )
    input_dir = (
        base
        / "01_inputs"
    )
    neighborhood_dir = (
        base
        / "02_neighborhoods"
    )
    phylo_dir = (
        base
        / "03_phylogeny"
    )
    congruence_dir = (
        base
        / "04_tree_congruence"
    )
    boundary_dir = (
        base
        / "05_locus_boundaries"
    )
    summary_dir = (
        base
        / "06_summary"
    )
    qa_dir = (
        base
        / "00_QA"
    )

    for directory in (
        congruence_dir,
        boundary_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    registry_path = (
        input_dir
        / "MCRII_17_locus_representatives_v01.tsv"
    )
    species_tree_path = (
        input_dir
        / "Methanobrevibacter146_species_tree_v01.treefile"
    )
    combined_hypa_tree_path = (
        input_dir
        / "K04651_HypA_all_haplotype_tree_v01.treefile"
    )
    hypa_hap_registry_path = (
        input_dir
        / "K04651_HypA_haplotype_registry_v01.tsv"
    )
    family_presence_path = (
        neighborhood_dir
        / "MCRII_17_family_presence_by_window_v01.tsv.gz"
    )
    normalized_neighborhood_path = (
        neighborhood_dir
        / "MCRII_17_normalized_neighborhood_order_v01.tsv.gz"
    )
    signature_path = (
        neighborhood_dir
        / "MCRII_17_ordered_neighborhood_signatures_v01.tsv"
    )
    tree_paths = {
        "species_tree": (
            species_tree_path
        ),
        "McrA_tree": (
            phylo_dir
            / "MCRII_17_McrA_tree_v01.treefile"
        ),
        "McrB_tree": (
            phylo_dir
            / "MCRII_17_McrB_tree_v01.treefile"
        ),
        "McrAB_tree": (
            phylo_dir
            / "MCRII_17_McrAB_tree_v01.treefile"
        ),
        "linked_HypA_tree": (
            phylo_dir
            / "OG0002535_8_cluster_tree_v01.treefile"
        ),
    }

    for path in [
        registry_path,
        family_presence_path,
        normalized_neighborhood_path,
        signature_path,
        combined_hypa_tree_path,
        hypa_hap_registry_path,
        *tree_paths.values(),
    ]:
        if not Path(
            path
        ).is_file():
            raise SystemExit(
                f"Required Phase 10I input missing: "
                f"{path}"
            )

    registry = read_tsv(
        registry_path,
        dtype=str,
    )
    family_presence = read_tsv(
        family_presence_path
    )
    normalized_neighborhood = read_tsv(
        normalized_neighborhood_path
    )
    signatures = read_tsv(
        signature_path
    )
    hypa_hap_registry = read_tsv(
        hypa_hap_registry_path,
        dtype=str,
    )

    registry[
        "linked_HypA_present_bool"
    ] = registry[
        "linked_HypA_present"
    ].map(
        bool_value
    )
    linked_clusters = set(
        registry.loc[
            registry[
                "linked_HypA_present_bool"
            ],
            "cluster_id",
        ]
    )
    all_clusters = set(
        registry[
            "cluster_id"
        ]
    )

    species_full = Phylo.read(
        species_tree_path,
        "newick",
    )
    species_tree = (
        prune_and_rename_species_tree(
            species_full,
            registry,
        )
    )
    trees = {
        "species_tree": (
            species_tree
        ),
        "McrA_tree": Phylo.read(
            tree_paths[
                "McrA_tree"
            ],
            "newick",
        ),
        "McrB_tree": Phylo.read(
            tree_paths[
                "McrB_tree"
            ],
            "newick",
        ),
        "McrAB_tree": Phylo.read(
            tree_paths[
                "McrAB_tree"
            ],
            "newick",
        ),
    }

    for name, tree in trees.items():
        tips = {
            tip.name
            for tip in tree.get_terminals()
        }

        if tips != all_clusters:
            raise SystemExit(
                f"{name} tips differ from the 17 "
                "selected clusters"
            )

    clustering_rows = []

    for name, tree in trees.items():
        summary = trait_summary(
            tree,
            linked_clusters,
        )
        exact = exact_trait_clustering_p(
            tree,
            linked_clusters,
        )
        clustering_rows.append(
            {
                "tree_id": name,
                **summary,
                **exact,
            }
        )

    clustering = pd.DataFrame(
        clustering_rows
    )
    clustering.to_csv(
        congruence_dir
        / "linked_HypA_trait_clustering_across_trees_v01.tsv",
        sep="\t",
        index=False,
    )

    # RF comparisons among the four 17-tip trees.
    rf_rows = []

    for first_name, second_name in itertools.combinations(
        trees,
        2,
    ):
        result = normalized_rf(
            trees[
                first_name
            ],
            trees[
                second_name
            ],
        )
        order = sorted(
            all_clusters
        )
        first_distance = patristic_matrix(
            trees[
                first_name
            ],
            order,
        )
        second_distance = patristic_matrix(
            trees[
                second_name
            ],
            order,
        )
        correlation = spearmanr(
            upper_triangle(
                first_distance,
                order,
            ),
            upper_triangle(
                second_distance,
                order,
            ),
        )
        rf_rows.append(
            {
                "tree_1": (
                    first_name
                ),
                "tree_2": (
                    second_name
                ),
                **result,
                "patristic_Spearman_rho": (
                    correlation.statistic
                ),
                "patristic_Spearman_p": (
                    correlation.pvalue
                ),
            }
        )

    rf_table = pd.DataFrame(
        rf_rows
    )

    # Eight-tip HypA comparisons.
    hypa_tree = Phylo.read(
        tree_paths[
            "linked_HypA_tree"
        ],
        "newick",
    )
    hypa_tips = {
        tip.name
        for tip in hypa_tree.get_terminals()
    }

    if hypa_tips != linked_clusters:
        raise SystemExit(
            "Linked-HypA tree tips differ from the "
            "eight linked clusters"
        )

    eight_rows = []

    for name, tree in trees.items():
        pruned = prune_tree(
            tree,
            linked_clusters,
        )
        rf = normalized_rf(
            hypa_tree,
            pruned,
        )
        order = sorted(
            linked_clusters
        )
        hypa_distance = patristic_matrix(
            hypa_tree,
            order,
        )
        other_distance = patristic_matrix(
            pruned,
            order,
        )
        exact = exact_distance_permutation(
            hypa_distance,
            other_distance,
            order,
        )
        eight_rows.append(
            {
                "tree_1": (
                    "linked_HypA_tree"
                ),
                "tree_2": (
                    name
                ),
                **rf,
                **exact,
            }
        )

    eight_table = pd.DataFrame(
        eight_rows
    )
    rf_table.to_csv(
        congruence_dir
        / "tree_RF_and_distance_congruence_v01.tsv",
        sep="\t",
        index=False,
    )
    eight_table.to_csv(
        congruence_dir
        / "linked_HypA_vs_species_and_MCR_trees_v01.tsv",
        sep="\t",
        index=False,
    )

    # Test linked HypA monophyly and support in the full K04651 tree.
    combined_hypa = Phylo.read(
        combined_hypa_tree_path,
        "newick",
    )
    linked_haps = set(
        hypa_hap_registry.loc[
            hypa_hap_registry[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "haplotype_id",
        ]
    )
    linked_mrca = combined_hypa.common_ancestor(
        list(
            linked_haps
        )
    )
    linked_descendants = {
        tip.name
        for tip in linked_mrca.get_terminals()
    }
    sh_alrt, ultrafast = parse_support(
        linked_mrca
    )
    paralog_summary = pd.DataFrame(
        [
            {
                "linked_HypA_haplotypes": len(
                    linked_haps
                ),
                "MRCA_descendant_haplotypes": len(
                    linked_descendants
                ),
                "MRCA_linked_haplotype_purity": (
                    len(
                        linked_descendants
                        & linked_haps
                    )
                    / len(
                        linked_descendants
                    )
                ),
                "linked_HypA_monophyletic": (
                    linked_descendants
                    == linked_haps
                ),
                "MRCA_SH_aLRT": (
                    sh_alrt
                ),
                "MRCA_UFBoot": (
                    ultrafast
                ),
                "MRCA_branch_length": (
                    linked_mrca.branch_length
                ),
            }
        ]
    )
    paralog_summary.to_csv(
        congruence_dir
        / "linked_HypA_paralog_monophyly_v01.tsv",
        sep="\t",
        index=False,
    )

    # Linked-vs-unlinked family enrichment by physical window.
    enrichment_rows = []

    for window_bp, table in family_presence.groupby(
        "window_bp",
        sort=True,
    ):
        families = sorted(
            set(
                table[
                    "family_id"
                ]
            )
        )

        for family_id in families:
            current = table[
                table[
                    "family_id"
                ].eq(
                    family_id
                )
            ]
            present_clusters = set(
                current[
                    "cluster_id"
                ]
            )
            linked_present = len(
                present_clusters
                & linked_clusters
            )
            unlinked_present = len(
                present_clusters
                - linked_clusters
            )
            result = fisher_exact(
                [
                    [
                        linked_present,
                        8
                        - linked_present,
                    ],
                    [
                        unlinked_present,
                        9
                        - unlinked_present,
                    ],
                ],
                alternative="two-sided",
            )
            odds_ratio = (
                (
                    linked_present
                    + 0.5
                )
                * (
                    9
                    - unlinked_present
                    + 0.5
                )
            ) / (
                (
                    8
                    - linked_present
                    + 0.5
                )
                * (
                    unlinked_present
                    + 0.5
                )
            )
            enrichment_rows.append(
                {
                    "window_bp": (
                        window_bp
                    ),
                    "family_id": (
                        family_id
                    ),
                    "linked_present": (
                        linked_present
                    ),
                    "linked_absent": (
                        8
                        - linked_present
                    ),
                    "unlinked_present": (
                        unlinked_present
                    ),
                    "unlinked_absent": (
                        9
                        - unlinked_present
                    ),
                    "linked_prevalence": (
                        linked_present
                        / 8
                    ),
                    "unlinked_prevalence": (
                        unlinked_present
                        / 9
                    ),
                    "prevalence_difference": (
                        linked_present
                        / 8
                        - unlinked_present
                        / 9
                    ),
                    "haldane_odds_ratio": (
                        odds_ratio
                    ),
                    "Fisher_p": (
                        result.pvalue
                    ),
                    "is_MCR_gene_family": bool(
                        current[
                            "is_MCR_gene"
                        ].map(
                            bool_value
                        ).any()
                    ),
                    "MCR_gene_names": ";".join(
                        sorted(
                            {
                                value
                                for value in current[
                                    "MCR_gene_name"
                                ]
                                if str(
                                    value
                                ).strip()
                            }
                        )
                    ),
                }
            )

    enrichment = pd.DataFrame(
        enrichment_rows
    )
    enrichment[
        "Fisher_q_BH"
    ] = (
        enrichment.groupby(
            "window_bp"
        )[
            "Fisher_p"
        ].transform(
            lambda values: bh_adjust(
                values
            )
        )
    )
    enrichment[
        "candidate_class_v01"
    ] = np.select(
        [
            enrichment[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            enrichment[
                "Fisher_q_BH"
            ].le(
                0.05
            )
            & enrichment[
                "prevalence_difference"
            ].ge(
                0.50
            ),
            enrichment[
                "prevalence_difference"
            ].ge(
                0.50
            )
            & enrichment[
                "Fisher_p"
            ].le(
                0.10
            ),
        ],
        [
            "LINKED_HYPA_POSITIVE_CONTROL",
            "LINKED_LOCUS_ENRICHED_FAMILY",
            "EXPLORATORY_LINKED_FAMILY",
        ],
        default="NOT_ENRICHED",
    )
    enrichment.to_csv(
        boundary_dir
        / "MCRII_linked_vs_unlinked_family_enrichment_v01.tsv",
        sep="\t",
        index=False,
    )

    # Identify the shared linked block and variable boundaries.
    linked_normalized = normalized_neighborhood[
        normalized_neighborhood[
            "linked_HypA_present"
        ].map(
            bool_value
        )
    ].copy()
    linked_family_summary = (
        linked_normalized[
            linked_normalized[
                "family_id"
            ].fillna(
                ""
            ).ne(
                ""
            )
        ]
        .drop_duplicates(
            subset=[
                "MCR_locus_id",
                "family_id",
            ]
        )
        .groupby(
            "family_id",
            as_index=False,
        )
        .agg(
            linked_loci_present=(
                "MCR_locus_id",
                "nunique",
            ),
            median_normalized_position_bp=(
                "normalized_midpoint_from_mcrB_bp",
                "median",
            ),
            minimum_normalized_position_bp=(
                "normalized_midpoint_from_mcrB_bp",
                "min",
            ),
            maximum_normalized_position_bp=(
                "normalized_midpoint_from_mcrB_bp",
                "max",
            ),
            any_MCR_gene=(
                "is_MCR_gene",
                lambda values: bool(
                    pd.Series(
                        values
                    ).map(
                        bool_value
                    ).any()
                ),
            ),
            MCR_gene_names=(
                "MCR_gene_name",
                lambda values: ";".join(
                    sorted(
                        {
                            value
                            for value in values
                            if str(
                                value
                            ).strip()
                        }
                    )
                ),
            ),
        )
    )
    linked_family_summary[
        "shared_block_status"
    ] = np.select(
        [
            linked_family_summary[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            linked_family_summary[
                "linked_loci_present"
            ].eq(
                8
            )
            & linked_family_summary[
                "any_MCR_gene"
            ].map(
                bool_value
            ),
            linked_family_summary[
                "linked_loci_present"
            ].eq(
                8
            ),
            linked_family_summary[
                "linked_loci_present"
            ].ge(
                7
            ),
        ],
        [
            "HYPA_LINKED_CORE",
            "MCR_CORE",
            "LINKED_SHARED_NON_MCR",
            "LINKED_NEAR_CORE",
        ],
        default="VARIABLE_FLANK",
    )
    linked_family_summary = (
        linked_family_summary.sort_values(
            "median_normalized_position_bp"
        )
    )
    linked_family_summary.to_csv(
        boundary_dir
        / "linked_MCRII_shared_family_block_v01.tsv",
        sep="\t",
        index=False,
    )

    linked_signatures = signatures[
        signatures[
            "linked_HypA_present"
        ].map(
            bool_value
        )
    ]
    unlinked_signatures = signatures[
        ~signatures[
            "linked_HypA_present"
        ].map(
            bool_value
        )
    ]
    signature_summary = pd.DataFrame(
        [
            {
                "locus_group": (
                    "linked_HypA"
                ),
                "loci": len(
                    linked_signatures
                ),
                "unique_20kb_signatures": (
                    linked_signatures[
                        "ordered_20kb_signature"
                    ].nunique()
                ),
                "most_common_signature_frequency": int(
                    linked_signatures[
                        "ordered_20kb_signature"
                    ].value_counts().max()
                ),
            },
            {
                "locus_group": (
                    "unlinked_MCRII"
                ),
                "loci": len(
                    unlinked_signatures
                ),
                "unique_20kb_signatures": (
                    unlinked_signatures[
                        "ordered_20kb_signature"
                    ].nunique()
                ),
                "most_common_signature_frequency": int(
                    unlinked_signatures[
                        "ordered_20kb_signature"
                    ].value_counts().max()
                ),
            },
        ]
    )
    signature_summary.to_csv(
        boundary_dir
        / "MCRII_neighborhood_signature_diversity_v01.tsv",
        sep="\t",
        index=False,
    )

    species_row = clustering[
        clustering[
            "tree_id"
        ].eq(
            "species_tree"
        )
    ].iloc[
        0
    ]
    mcrab_row = clustering[
        clustering[
            "tree_id"
        ].eq(
            "McrAB_tree"
        )
    ].iloc[
        0
    ]
    hypa_mcrab = eight_table[
        eight_table[
            "tree_2"
        ].eq(
            "McrAB_tree"
        )
    ].iloc[
        0
    ]
    hypa_species = eight_table[
        eight_table[
            "tree_2"
        ].eq(
            "species_tree"
        )
    ].iloc[
        0
    ]
    paralog = paralog_summary.iloc[
        0
    ]

    enriched_10kb = enrichment[
        enrichment[
            "window_bp"
        ].eq(
            10000
        )
        & enrichment[
            "candidate_class_v01"
        ].isin(
            [
                "LINKED_HYPA_POSITIVE_CONTROL",
                "LINKED_LOCUS_ENRICHED_FAMILY",
            ]
        )
    ]

    evidence_rows = [
        (
            "linked_HypA_haplotype_monophyly",
            bool(
                paralog[
                    "linked_HypA_monophyletic"
                ]
            ),
        ),
        (
            "linked_HypA_haplotype_clade_SH_aLRT",
            paralog[
                "MRCA_SH_aLRT"
            ],
        ),
        (
            "linked_HypA_haplotype_clade_UFBoot",
            paralog[
                "MRCA_UFBoot"
            ],
        ),
        (
            "species_tree_linked_trait_Fitch_changes",
            int(
                species_row[
                    "Fitch_minimum_changes"
                ]
            ),
        ),
        (
            "species_tree_linked_trait_exact_p",
            float(
                species_row[
                    "exact_lower_tail_p"
                ]
            ),
        ),
        (
            "McrAB_tree_linked_trait_Fitch_changes",
            int(
                mcrab_row[
                    "Fitch_minimum_changes"
                ]
            ),
        ),
        (
            "McrAB_tree_linked_trait_exact_p",
            float(
                mcrab_row[
                    "exact_lower_tail_p"
                ]
            ),
        ),
        (
            "linked_HypA_vs_McrAB_normalized_RF",
            float(
                hypa_mcrab[
                    "normalized_RF"
                ]
            ),
        ),
        (
            "linked_HypA_vs_species_normalized_RF",
            float(
                hypa_species[
                    "normalized_RF"
                ]
            ),
        ),
        (
            "linked_HypA_vs_McrAB_distance_rho",
            float(
                hypa_mcrab[
                    "Spearman_rho"
                ]
            ),
        ),
        (
            "linked_HypA_vs_McrAB_exact_p",
            float(
                hypa_mcrab[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "linked_HypA_vs_species_distance_rho",
            float(
                hypa_species[
                    "Spearman_rho"
                ]
            ),
        ),
        (
            "linked_HypA_vs_species_exact_p",
            float(
                hypa_species[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "10kb_FDR_supported_linked_families",
            len(
                enriched_10kb
            ),
        ),
        (
            "10kb_FDR_supported_non_HypA_families",
            int(
                (
                    enriched_10kb[
                        "family_id"
                    ]
                    != "OG0002535"
                ).sum()
            ),
        ),
    ]
    write_metrics(
        summary_dir
        / "phase10i_key_findings_v01.tsv",
        evidence_rows,
    )

    interpretation = """# Phase 10I interpretation framework v01

## Why the species-tree result is not enough

The linked HypA trait forms eight isolated positive islands on the
species tree. A one-gain model requires 56 losses, making simple
vertical inheritance implausible. However, this does not by itself
distinguish:

1. cotransfer of an MCRII-HypA locus;
2. repeated insertion of the same HypA paralog upstream of distinct
   MCRII loci;
3. unresolved species-tree discordance.

## Evidence for locus cotransfer

The strongest support for cotransfer is obtained when:

- linked HypA clusters substantially more strongly on the McrAB
  tree than on the species tree;
- the exact fixed-case clustering P value is small on the McrAB
  tree but not on the species tree;
- the eight-tip HypA tree is closer to the McrAB tree than to the
  species tree by normalized RF and patristic-distance correlation;
- a multi-gene linked block, rather than HypA alone, is repeatedly
  conserved around MCRII.

## Evidence for repeated HypA insertion

Repeated insertion is more consistent with:

- linked HypA remaining scattered on McrA, McrB and McrAB trees;
- HypA being the only linked-specific family in the 5–10-kb locus
  neighborhood;
- the core MCRII architecture being shared by linked and unlinked
  loci;
- distinct local flanking-family boundaries around each insertion.

## Required wording

Even if cotransfer is supported, use:

`phylogenetic and syntenic evidence is consistent with transfer of
an MCRII-linked HypA paralog`

rather than claiming a demonstrated horizontal-transfer event.
Direction, donor and transfer timing require explicit reconciliation
and broader outgroup sampling.

## Next phase

- Cotransfer-supported result: reconstruct transfer boundaries,
  broaden MCRII outgroups and reconcile McrAB/HypA/species trees.
- Repeated-insertion result: analyse the approximately 1.26-kb
  intergenic integration site and conserved promoter motifs.
- In either case: model canonical and linked HypA structures in
  parallel, because OG0002535 is an additional paralog rather than
  the sole HypA system.
"""

    (
        summary_dir
        / "phase10i_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "tree_trait_comparisons",
            len(
                clustering
            ),
        ),
        (
            "seventeen_tip_RF_comparisons",
            len(
                rf_table
            ),
        ),
        (
            "eight_tip_HypA_tree_comparisons",
            len(
                eight_table
            ),
        ),
        (
            "exact_trait_combinations_per_tree",
            math.comb(
                17,
                8,
            ),
        ),
        (
            "exact_distance_permutations_per_8tip_comparison",
            math.factorial(
                8
            ),
        ),
        (
            "family_enrichment_tests",
            len(
                enrichment
            ),
        ),
        (
            "linked_shared_family_rows",
            len(
                linked_family_summary
            ),
        ),
        (
            "linked_HypA_monophyletic",
            bool(
                paralog[
                    "linked_HypA_monophyletic"
                ]
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10i_MCRII_locus_transfer_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "four_17tip_trait_trees": (
            len(
                clustering
            )
            == 4
        ),
        "all_exact_trait_combinations_complete": (
            clustering[
                "exact_combinations"
            ].eq(
                math.comb(
                    17,
                    8,
                )
            ).all()
        ),
        "four_HypA_8tip_tree_comparisons": (
            len(
                eight_table
            )
            == 4
        ),
        "all_exact_8factorial_tests_complete": (
            eight_table[
                "exact_permutations"
            ].eq(
                math.factorial(
                    8
                )
            ).all()
        ),
        "linked_HypA_clade_is_monophyletic": (
            bool(
                paralog[
                    "linked_HypA_monophyletic"
                ]
            )
        ),
        "three_physical_windows_tested": (
            enrichment[
                "window_bp"
            ].nunique()
            == 3
        ),
        "OG0002535_positive_control_recovered": (
            enrichment[
                "family_id"
            ].eq(
                "OG0002535"
            ).any()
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
            for key, value in (
                checks.items()
            )
        ]
    )
    check_table.to_csv(
        qa_dir
        / "phase10i_expected_checks_v01.tsv",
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
            "Phase 10I checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10I key findings:"
    )

    for metric, value in evidence_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] MCRII-locus transfer and "
        "integration-boundary analysis completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
