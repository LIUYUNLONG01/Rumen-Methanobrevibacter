#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import itertools
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from scipy.stats import (
    fisher_exact,
    mannwhitneyu,
    spearmanr,
)
from statsmodels.stats.multitest import multipletests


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
    numeric = pd.to_numeric(
        values,
        errors="coerce",
    ).to_numpy(
        dtype=float
    )
    output = np.full(
        len(
            numeric
        ),
        np.nan,
    )
    valid = np.isfinite(
        numeric
    )

    if valid.any():
        output[
            valid
        ] = multipletests(
            numeric[
                valid
            ],
            method="fdr_bh",
        )[1]

    return output


def alignment_records(
    path: Path,
) -> tuple[
    list[str],
    list[str],
]:
    records = list(
        SeqIO.parse(
            path,
            "fasta",
        )
    )

    return (
        [
            record.id
            for record in records
        ],
        [
            str(
                record.seq
            ).upper()
            for record in records
        ],
    )


def pairwise_identity_table(
    path: Path,
) -> pd.DataFrame:
    identifiers, sequences = (
        alignment_records(
            path
        )
    )
    rows = []

    for first in range(
        len(
            identifiers
        )
    ):
        for second in range(
            first + 1,
            len(
                identifiers
            ),
        ):
            valid = [
                (
                    a,
                    b,
                )
                for a, b in zip(
                    sequences[
                        first
                    ],
                    sequences[
                        second
                    ],
                )
                if (
                    a not in {
                        "-",
                        "X",
                        "N",
                        "?",
                    }
                    and b not in {
                        "-",
                        "X",
                        "N",
                        "?",
                    }
                )
            ]
            identity = (
                sum(
                    a == b
                    for a, b in valid
                )
                / len(
                    valid
                )
                if valid
                else np.nan
            )
            rows.append(
                {
                    "sequence_1": (
                        identifiers[
                            first
                        ]
                    ),
                    "sequence_2": (
                        identifiers[
                            second
                        ]
                    ),
                    "comparable_sites": len(
                        valid
                    ),
                    "identity_fraction": (
                        identity
                    ),
                }
            )

    return pd.DataFrame(
        rows
    )


def sequence_feature_table(
    path: Path,
    mapping: pd.DataFrame,
) -> pd.DataFrame:
    family_map = mapping.set_index(
        "haplotype_id"
    )[
        "family_id"
    ].to_dict()
    rows = []

    for record in SeqIO.parse(
        path,
        "fasta",
    ):
        sequence = str(
            record.seq
        ).upper().replace(
            "-",
            ""
        )
        cysteine = sequence.count(
            "C"
        )
        histidine = sequence.count(
            "H"
        )
        cys_pairs = sum(
            1
            for index, amino_acid in enumerate(
                sequence
            )
            if amino_acid == "C"
            and any(
                sequence[
                    second
                ] == "C"
                for second in range(
                    index + 1,
                    min(
                        len(
                            sequence
                        ),
                        index + 5,
                    ),
                )
            )
        )

        rows.append(
            {
                "haplotype_id": (
                    record.id
                ),
                "family_id": (
                    family_map[
                        record.id
                    ]
                ),
                "length_aa": len(
                    sequence
                ),
                "cysteine_count": (
                    cysteine
                ),
                "cysteine_fraction": (
                    cysteine
                    / len(
                        sequence
                    )
                ),
                "histidine_count": (
                    histidine
                ),
                "histidine_fraction": (
                    histidine
                    / len(
                        sequence
                    )
                ),
                "Cys_pair_events_gap0to3": (
                    cys_pairs
                ),
                "N_terminal_20aa": (
                    sequence[
                        :20
                    ]
                ),
            }
        )

    return pd.DataFrame(
        rows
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
            for child in (
                clade.clades
            )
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
        parent_all_positive: bool,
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
            and not parent_all_positive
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


def clade_trait_summary(
    tree: Phylo.BaseTree.Tree,
    trait_name: str,
    states: dict[
        str,
        int,
    ],
) -> dict[str, object]:
    positive = {
        tip
        for tip, value in states.items()
        if int(
            value
        )
        == 1
    }

    if not positive:
        return {
            "trait": trait_name,
            "positive_tips": 0,
        }

    mrca = tree.common_ancestor(
        list(
            positive
        )
    )
    descendants = {
        tip.name
        for tip in mrca.get_terminals()
    }
    negative_descendants = (
        descendants
        - positive
    )
    external_positive = (
        positive
        - descendants
    )
    islands = positive_islands(
        tree,
        positive,
    )

    return {
        "trait": trait_name,
        "positive_tips": len(
            positive
        ),
        "Fitch_minimum_changes": (
            fitch_score(
                tree,
                states,
            )
        ),
        "MRCA_descendant_tips": len(
            descendants
        ),
        "MRCA_positive_tips": len(
            positive
            & descendants
        ),
        "MRCA_negative_tips": len(
            negative_descendants
        ),
        "MRCA_positive_purity": (
            len(
                positive
                & descendants
            )
            / len(
                descendants
            )
        ),
        "positive_tips_outside_MRCA": len(
            external_positive
        ),
        "Dollo_one_gain_implied_losses": len(
            negative_descendants
        ),
        "maximal_pure_positive_islands": len(
            islands
        ),
        "largest_positive_island_size": max(
            [
                len(
                    island
                )
                for island in islands
            ],
            default=0,
        ),
        "positive_island_tip_sets": ";".join(
            ",".join(
                sorted(
                    island
                )
            )
            for island in islands
        ),
    }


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


def residualize(
    response: np.ndarray,
    covariate: np.ndarray,
) -> np.ndarray:
    design = np.column_stack(
        [
            np.ones(
                len(
                    response
                )
            ),
            covariate,
        ]
    )

    return (
        response
        - design
        @ np.linalg.lstsq(
            design,
            response,
            rcond=None,
        )[
            0
        ]
    )


def exact_distance_permutation(
    hypa: pd.DataFrame,
    mcra: pd.DataFrame,
    species: pd.DataFrame,
    order: list[str],
) -> pd.DataFrame:
    hypa_vector = upper_triangle(
        hypa,
        order,
    )
    mcra_vector = upper_triangle(
        mcra,
        order,
    )
    species_vector = upper_triangle(
        species,
        order,
    )
    valid = (
        np.isfinite(
            hypa_vector
        )
        & np.isfinite(
            mcra_vector
        )
        & np.isfinite(
            species_vector
        )
    )
    hypa_vector = hypa_vector[
        valid
    ]
    mcra_vector = mcra_vector[
        valid
    ]
    species_vector = species_vector[
        valid
    ]
    observed_raw = spearmanr(
        hypa_vector,
        mcra_vector,
    ).statistic
    hypa_residual = residualize(
        hypa_vector,
        species_vector,
    )
    mcra_residual = residualize(
        mcra_vector,
        species_vector,
    )
    observed_partial = spearmanr(
        hypa_residual,
        mcra_residual,
    ).statistic
    raw_exceed = 0
    partial_exceed = 0
    total = 0

    for permuted in itertools.permutations(
        order
    ):
        permuted_vector = upper_triangle(
            mcra,
            list(
                permuted
            ),
        )[
            valid
        ]
        raw = spearmanr(
            hypa_vector,
            permuted_vector,
        ).statistic
        permuted_residual = residualize(
            permuted_vector,
            species_vector,
        )
        partial = spearmanr(
            hypa_residual,
            permuted_residual,
        ).statistic
        total += 1

        if (
            np.isfinite(
                raw
            )
            and abs(
                raw
            )
            >= abs(
                observed_raw
            )
        ):
            raw_exceed += 1

        if (
            np.isfinite(
                partial
            )
            and abs(
                partial
            )
            >= abs(
                observed_partial
            )
        ):
            partial_exceed += 1

    return pd.DataFrame(
        [
            {
                "comparison": (
                    "HypA_vs_McrA_raw"
                ),
                "Spearman_rho": (
                    observed_raw
                ),
                "exact_permutations": (
                    total
                ),
                "exact_two_sided_p": (
                    raw_exceed
                    / total
                ),
            },
            {
                "comparison": (
                    "HypA_vs_McrA_controlling_species_distance"
                ),
                "Spearman_rho": (
                    observed_partial
                ),
                "exact_permutations": (
                    total
                ),
                "exact_two_sided_p": (
                    partial_exceed
                    / total
                ),
            },
        ]
    )


def alignment_conservation(
    path: Path,
    label: str,
) -> tuple[
    pd.DataFrame,
    dict[str, object],
]:
    identifiers, sequences = (
        alignment_records(
            path
        )
    )
    length = len(
        sequences[
            0
        ]
    )
    rows = []
    informative_columns = 0
    fully_conserved = 0

    for position in range(
        length
    ):
        residues = [
            sequence[
                position
            ]
            for sequence in sequences
            if sequence[
                position
            ]
            not in {
                "-",
                "N",
                "?",
            }
        ]

        if not residues:
            continue

        informative_columns += 1
        counts = Counter(
            residues
        )
        consensus, count = counts.most_common(
            1
        )[
            0
        ]
        fraction = count / len(
            residues
        )

        if fraction == 1.0:
            fully_conserved += 1

        rows.append(
            {
                "alignment_id": (
                    label
                ),
                "alignment_position_1based": (
                    position
                    + 1
                ),
                "nongap_sequences": len(
                    residues
                ),
                "consensus_base": (
                    consensus
                ),
                "consensus_fraction": (
                    fraction
                ),
                "fully_conserved": (
                    fraction
                    == 1.0
                ),
            }
        )

    identity = pairwise_identity_table(
        path
    )

    return (
        pd.DataFrame(
            rows
        ),
        {
            "alignment_id": label,
            "sequences": len(
                identifiers
            ),
            "alignment_length": (
                length
            ),
            "informative_columns": (
                informative_columns
            ),
            "fully_conserved_columns": (
                fully_conserved
            ),
            "fully_conserved_fraction": (
                fully_conserved
                / informative_columns
                if informative_columns
                else np.nan
            ),
            "pairwise_identity_median": float(
                identity[
                    "identity_fraction"
                ].median()
            ),
            "pairwise_identity_minimum": float(
                identity[
                    "identity_fraction"
                ].min()
            ),
            "pairwise_identity_maximum": float(
                identity[
                    "identity_fraction"
                ].max()
            ),
        },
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
        / "10_HypA_paralog_origin"
    )
    input_dir = (
        base
        / "01_inputs"
    )
    regulatory_dir = (
        base
        / "02_regulatory_sequences"
    )
    phylo_dir = (
        base
        / "03_HypA_paralog_phylogeny"
    )
    origin_dir = (
        base
        / "04_origin_and_conditional_modules"
    )
    summary_dir = (
        base
        / "05_summary"
    )
    qa_dir = (
        base
        / "00_QA"
    )

    for directory in (
        origin_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    hap_registry_path = (
        input_dir
        / "K04651_HypA_haplotype_registry_v01.tsv"
    )
    genome_copy_path = (
        input_dir
        / "K04651_HypA_copy_architecture_by_genome_v01.tsv"
    )
    cluster_copy_path = (
        input_dir
        / "K04651_HypA_copy_architecture_by_cluster_v01.tsv"
    )
    trait_path = (
        input_dir
        / "HypA_MCRII_species_tree_trait_matrix_v01.tsv"
    )
    cluster_presence_path = (
        input_dir
        / "targeted_KOfam_cluster_presence_matrix_v01.tsv"
    )
    module_burden_path = (
        input_dir
        / "targeted_module_burden_by_cluster_v01.tsv"
    )
    hypa_distance_path = (
        input_dir
        / "OG0002535_cluster_p_distance_matrix_v01.tsv"
    )
    mcra_distance_path = (
        input_dir
        / "MCRII_McrA_cluster_p_distance_matrix_v01.tsv"
    )
    species_distance_path = (
        input_dir
        / "species_tree_8cluster_patristic_distance_matrix_v01.tsv"
    )
    tree_path = (
        input_dir
        / "Methanobrevibacter146_species_tree_v01.treefile"
    )
    pair_registry_path = (
        input_dir
        / "HypA_McrA_cluster_pair_registry_v01.tsv"
    )
    all_alignment_path = (
        phylo_dir
        / "K04651_HypA_all_haplotype_alignment_v01.faa"
    )
    linked_alignment_path = (
        phylo_dir
        / "OG0002535_MCRII_linked_HypA_alignment_v01.faa"
    )
    regulatory_registry_path = (
        regulatory_dir
        / "HypA_mcrB_regulatory_interval_registry_v01.tsv"
    )

    for path in (
        hap_registry_path,
        genome_copy_path,
        cluster_copy_path,
        trait_path,
        cluster_presence_path,
        module_burden_path,
        hypa_distance_path,
        mcra_distance_path,
        species_distance_path,
        tree_path,
        pair_registry_path,
        all_alignment_path,
        linked_alignment_path,
        regulatory_registry_path,
        regulatory_dir
        / "HypA_mcrB_full_intergenic_alignment_v01.fna",
        regulatory_dir
        / "HypA_upstream_300bp_alignment_v01.fna",
        regulatory_dir
        / "mcrB_upstream_300bp_alignment_v01.fna",
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required Phase 10H input missing: "
                f"{path}"
            )

    hap_registry = read_tsv(
        hap_registry_path
    )
    genome_copy = read_tsv(
        genome_copy_path
    )
    cluster_copy = read_tsv(
        cluster_copy_path
    )
    trait = read_tsv(
        trait_path,
        dtype=str,
    )
    cluster_presence = read_tsv(
        cluster_presence_path
    )
    module_burden = read_tsv(
        module_burden_path
    )
    pair_registry = read_tsv(
        pair_registry_path,
        dtype=str,
    )
    regulatory_registry = read_tsv(
        regulatory_registry_path
    )

    features = sequence_feature_table(
        all_alignment_path,
        hap_registry,
    )
    features.to_csv(
        phylo_dir
        / "K04651_HypA_haplotype_sequence_features_v01.tsv",
        sep="\t",
        index=False,
    )
    identities = pairwise_identity_table(
        all_alignment_path
    )
    family_map = hap_registry.set_index(
        "haplotype_id"
    )[
        "family_id"
    ].to_dict()
    identities[
        "family_1"
    ] = identities[
        "sequence_1"
    ].map(
        family_map
    )
    identities[
        "family_2"
    ] = identities[
        "sequence_2"
    ].map(
        family_map
    )
    identities[
        "comparison_class"
    ] = np.where(
        identities[
            "family_1"
        ].eq(
            identities[
                "family_2"
            ]
        ),
        identities[
            "family_1"
        ]
        + "_within",
        "between_orthogroups",
    )
    identities.to_csv(
        phylo_dir
        / "K04651_HypA_haplotype_pairwise_identity_v01.tsv",
        sep="\t",
        index=False,
    )

    identity_summary = (
        identities.groupby(
            "comparison_class",
            as_index=False,
        )
        .agg(
            sequence_pairs=(
                "identity_fraction",
                "size",
            ),
            identity_median=(
                "identity_fraction",
                "median",
            ),
            identity_minimum=(
                "identity_fraction",
                "min",
            ),
            identity_maximum=(
                "identity_fraction",
                "max",
            ),
            identity_mean=(
                "identity_fraction",
                "mean",
            ),
        )
    )
    identity_summary.to_csv(
        phylo_dir
        / "K04651_HypA_identity_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    feature_summary = (
        features.groupby(
            "family_id",
            as_index=False,
        )
        .agg(
            haplotypes=(
                "haplotype_id",
                "size",
            ),
            length_median=(
                "length_aa",
                "median",
            ),
            length_minimum=(
                "length_aa",
                "min",
            ),
            length_maximum=(
                "length_aa",
                "max",
            ),
            cysteine_count_median=(
                "cysteine_count",
                "median",
            ),
            cysteine_fraction_median=(
                "cysteine_fraction",
                "median",
            ),
            histidine_count_median=(
                "histidine_count",
                "median",
            ),
            Cys_pair_events_median=(
                "Cys_pair_events_gap0to3",
                "median",
            ),
        )
    )
    feature_summary.to_csv(
        phylo_dir
        / "K04651_HypA_family_sequence_feature_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Species-tree clade origin.
    tree = Phylo.read(
        tree_path,
        "newick",
    )
    trait[
        "MCRII_present_bool"
    ] = trait[
        "MCRII_present"
    ].map(
        bool_value
    )
    trait[
        "linked_HypA_bool"
    ] = trait[
        "OG0002535_linked_HypA_present"
    ].map(
        bool_value
    )
    trait[
        "canonical_HypA_bool"
    ] = trait[
        "OG0000680_canonical_HypA_present"
    ].map(
        bool_value
    )

    trait_summaries = []

    for name, column in (
        (
            "MCRII_present",
            "MCRII_present_bool",
        ),
        (
            "OG0002535_linked_HypA",
            "linked_HypA_bool",
        ),
        (
            "OG0000680_canonical_HypA",
            "canonical_HypA_bool",
        ),
    ):
        states = dict(
            zip(
                trait[
                    "species_tree_tip"
                ],
                trait[
                    column
                ].astype(
                    int
                ),
            )
        )
        trait_summaries.append(
            clade_trait_summary(
                tree,
                name,
                states,
            )
        )

    trait_summary = pd.DataFrame(
        trait_summaries
    )
    trait_summary.to_csv(
        origin_dir
        / "species_tree_trait_clade_origin_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    linked = trait[
        "linked_HypA_bool"
    ].astype(
        int
    )
    mcrii = trait[
        "MCRII_present_bool"
    ].astype(
        int
    )
    contingency = pd.crosstab(
        mcrii,
        linked,
    ).reindex(
        index=[
            0,
            1,
        ],
        columns=[
            0,
            1,
        ],
        fill_value=0,
    )
    trait_fisher = fisher_exact(
        contingency.to_numpy(),
        alternative="two-sided",
    )
    trait_association = pd.DataFrame(
        [
            {
                "trait_1": (
                    "MCRII_present"
                ),
                "trait_2": (
                    "OG0002535_linked_HypA"
                ),
                "MCRII_negative_HypA_negative": int(
                    contingency.loc[
                        0,
                        0,
                    ]
                ),
                "MCRII_negative_HypA_positive": int(
                    contingency.loc[
                        0,
                        1,
                    ]
                ),
                "MCRII_positive_HypA_negative": int(
                    contingency.loc[
                        1,
                        0,
                    ]
                ),
                "MCRII_positive_HypA_positive": int(
                    contingency.loc[
                        1,
                        1,
                    ]
                ),
                "Fisher_odds_ratio": (
                    trait_fisher.statistic
                ),
                "Fisher_p": (
                    trait_fisher.pvalue
                ),
                "note": (
                    "Descriptive association; species-tree "
                    "origin summary determines whether the "
                    "pattern reflects one ancestral integration."
                ),
            }
        ]
    )
    trait_association.to_csv(
        origin_dir
        / "MCRII_linked_HypA_trait_association_v01.tsv",
        sep="\t",
        index=False,
    )

    # Exact 8! distance-label permutation.
    hypa_distance = read_tsv(
        hypa_distance_path,
        index_col=0,
    )
    mcra_distance = read_tsv(
        mcra_distance_path,
        index_col=0,
    )
    species_distance = read_tsv(
        species_distance_path,
        index_col=0,
    )
    order = sorted(
        pair_registry[
            "cluster_id"
        ]
    )
    exact_correlation = exact_distance_permutation(
        hypa_distance,
        mcra_distance,
        species_distance,
        order,
    )
    exact_correlation.to_csv(
        origin_dir
        / "HypA_McrA_exact_8factorial_distance_permutation_v01.tsv",
        sep="\t",
        index=False,
    )

    # Conditional comparison within 17 MCRII-positive clusters.
    linked_clusters = set(
        trait.loc[
            trait[
                "linked_HypA_bool"
            ],
            "cluster_id",
        ]
    )
    mcrii_clusters = set(
        trait.loc[
            trait[
                "MCRII_present_bool"
            ],
            "cluster_id",
        ]
    )
    unlinked_clusters = (
        mcrii_clusters
        - linked_clusters
    )

    if len(
        linked_clusters
    ) != 8 or len(
        unlinked_clusters
    ) != 9:
        raise SystemExit(
            "Expected 8 linked and 9 unlinked MCRII clusters"
        )

    cluster_presence = cluster_presence.set_index(
        cluster_presence.columns[
            0
        ]
    )
    module_burden = module_burden.set_index(
        "cluster_id"
    )
    ko_rows = []

    for ko in cluster_presence.columns:
        linked_present = int(
            pd.to_numeric(
                cluster_presence.loc[
                    sorted(
                        linked_clusters
                    ),
                    ko,
                ],
                errors="coerce",
            ).sum()
        )
        unlinked_present = int(
            pd.to_numeric(
                cluster_presence.loc[
                    sorted(
                        unlinked_clusters
                    ),
                    ko,
                ],
                errors="coerce",
            ).sum()
        )
        result = fisher_exact(
            [
                [
                    linked_present,
                    len(
                        linked_clusters
                    )
                    - linked_present,
                ],
                [
                    unlinked_present,
                    len(
                        unlinked_clusters
                    )
                    - unlinked_present,
                ],
            ],
            alternative="two-sided",
        )
        ko_rows.append(
            {
                "KO": ko,
                "linked_clusters": len(
                    linked_clusters
                ),
                "unlinked_clusters": len(
                    unlinked_clusters
                ),
                "linked_present": (
                    linked_present
                ),
                "unlinked_present": (
                    unlinked_present
                ),
                "linked_prevalence": (
                    linked_present
                    / len(
                        linked_clusters
                    )
                ),
                "unlinked_prevalence": (
                    unlinked_present
                    / len(
                        unlinked_clusters
                    )
                ),
                "prevalence_difference": (
                    linked_present
                    / len(
                        linked_clusters
                    )
                    - unlinked_present
                    / len(
                        unlinked_clusters
                    )
                ),
                "Fisher_p": (
                    result.pvalue
                ),
            }
        )

    conditional_ko = pd.DataFrame(
        ko_rows
    )
    conditional_ko[
        "Fisher_q_BH"
    ] = bh_adjust(
        conditional_ko[
            "Fisher_p"
        ]
    )
    conditional_ko.to_csv(
        origin_dir
        / "MCRII_linked_vs_unlinked_targeted_KO_associations_v01.tsv",
        sep="\t",
        index=False,
    )

    burden_rows = []

    for category in [
        column
        for column in module_burden.columns
        if column
        not in {
            "MCR_state_v01",
        }
    ]:
        linked_values = pd.to_numeric(
            module_burden.loc[
                sorted(
                    linked_clusters
                ),
                category,
            ],
            errors="coerce",
        ).to_numpy(
            dtype=float
        )
        unlinked_values = pd.to_numeric(
            module_burden.loc[
                sorted(
                    unlinked_clusters
                ),
                category,
            ],
            errors="coerce",
        ).to_numpy(
            dtype=float
        )
        result = mannwhitneyu(
            linked_values,
            unlinked_values,
            alternative="two-sided",
        )
        burden_rows.append(
            {
                "module_category": (
                    category
                ),
                "linked_clusters": len(
                    linked_values
                ),
                "unlinked_clusters": len(
                    unlinked_values
                ),
                "linked_median_KO_count": float(
                    np.median(
                        linked_values
                    )
                ),
                "unlinked_median_KO_count": float(
                    np.median(
                        unlinked_values
                    )
                ),
                "median_difference": float(
                    np.median(
                        linked_values
                    )
                    - np.median(
                        unlinked_values
                    )
                ),
                "Mann_Whitney_p": (
                    result.pvalue
                ),
            }
        )

    conditional_burden = pd.DataFrame(
        burden_rows
    )
    conditional_burden[
        "Mann_Whitney_q_BH"
    ] = bh_adjust(
        conditional_burden[
            "Mann_Whitney_p"
        ]
    )
    conditional_burden.to_csv(
        origin_dir
        / "MCRII_linked_vs_unlinked_module_burden_v01.tsv",
        sep="\t",
        index=False,
    )

    linked_trait_rows = []

    for trait_column in (
        "has_mcrDG_fusion_bool",
        "is_C452A_cluster",
    ):
        positive = trait[
            trait[
                "MCRII_present_bool"
            ]
        ][
            trait_column
        ].map(
            bool_value
        )
        hypa = trait[
            trait[
                "MCRII_present_bool"
            ]
        ][
            "linked_HypA_bool"
        ]
        table = pd.crosstab(
            hypa,
            positive,
        ).reindex(
            index=[
                False,
                True,
            ],
            columns=[
                False,
                True,
            ],
            fill_value=0,
        )
        result = fisher_exact(
            table.to_numpy(),
            alternative="two-sided",
        )
        linked_trait_rows.append(
            {
                "secondary_trait": (
                    trait_column
                ),
                "linked_negative_trait_negative": int(
                    table.loc[
                        False,
                        False,
                    ]
                ),
                "linked_negative_trait_positive": int(
                    table.loc[
                        False,
                        True,
                    ]
                ),
                "linked_positive_trait_negative": int(
                    table.loc[
                        True,
                        False,
                    ]
                ),
                "linked_positive_trait_positive": int(
                    table.loc[
                        True,
                        True,
                    ]
                ),
                "Fisher_p": (
                    result.pvalue
                ),
            }
        )

    pd.DataFrame(
        linked_trait_rows
    ).to_csv(
        origin_dir
        / "linked_HypA_secondary_MCRII_traits_v01.tsv",
        sep="\t",
        index=False,
    )

    # Regulatory-sequence conservation.
    conservation_tables = []
    conservation_summaries = []

    for filename, label in (
        (
            "HypA_mcrB_full_intergenic_alignment_v01.fna",
            "full_HypA_mcrB_intergenic",
        ),
        (
            "HypA_upstream_300bp_alignment_v01.fna",
            "HypA_upstream_300bp",
        ),
        (
            "mcrB_upstream_300bp_alignment_v01.fna",
            "mcrB_upstream_300bp",
        ),
    ):
        table, summary = alignment_conservation(
            regulatory_dir
            / filename,
            label,
        )
        conservation_tables.append(
            table
        )
        conservation_summaries.append(
            summary
        )

    pd.concat(
        conservation_tables,
        ignore_index=True,
    ).to_csv(
        regulatory_dir
        / "regulatory_alignment_position_conservation_v01.tsv",
        sep="\t",
        index=False,
    )
    regulatory_summary = pd.DataFrame(
        conservation_summaries
    )
    regulatory_summary.to_csv(
        regulatory_dir
        / "regulatory_alignment_conservation_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Correct the core locus signature to include mcrD.
    synteny_source = (
        analysis
        / "20_rumen_pangenome"
        / "09_HypA_MCRII_module"
        / "03_neighborhood_annotation"
        / "01_parsed"
        / "MCRII_HypA_8_normalized_synteny_annotation_v01.tsv"
    )
    synteny = read_tsv(
        synteny_source
    )
    corrected_rows = []

    for locus_id, group in synteny.groupby(
        "MCR_locus_id",
        sort=True,
    ):
        group = group.sort_values(
            "normalized_gene_start_bp"
        )
        core_labels = []

        for _, row in group.iterrows():
            if (
                row[
                    "family_id"
                ]
                == "OG0002535"
            ):
                core_labels.append(
                    "HypA"
                )
            elif (
                row[
                    "MCR_gene_name"
                ]
                in {
                    "mcrA",
                    "mcrB",
                    "mcrG",
                    "mcrDG_fusion",
                }
            ):
                core_labels.append(
                    row[
                        "MCR_gene_name"
                    ]
                )
            elif str(
                row[
                    "KO"
                ]
            ).strip() == "K03422":
                core_labels.append(
                    "mcrD"
                )

        first = group.iloc[
            0
        ]
        corrected_rows.append(
            {
                "MCR_locus_id": (
                    locus_id
                ),
                "ANI_cluster_id": (
                    first[
                        "ANI_cluster_id"
                    ]
                ),
                "assigned_species": (
                    first[
                        "assigned_species"
                    ]
                ),
                "corrected_core_signature": (
                    "|".join(
                        core_labels
                    )
                ),
            }
        )

    corrected_synteny = pd.DataFrame(
        corrected_rows
    )
    corrected_synteny.to_csv(
        regulatory_dir
        / "MCRII_HypA_8_corrected_core_synteny_signatures_v01.tsv",
        sep="\t",
        index=False,
    )

    origin_linked = trait_summary[
        trait_summary[
            "trait"
        ].eq(
            "OG0002535_linked_HypA"
        )
    ].iloc[
        0
    ]
    identity_between = identity_summary[
        identity_summary[
            "comparison_class"
        ].eq(
            "between_orthogroups"
        )
    ].iloc[
        0
    ]
    linked_feature = feature_summary[
        feature_summary[
            "family_id"
        ].eq(
            "OG0002535"
        )
    ].iloc[
        0
    ]
    exact_raw = exact_correlation[
        exact_correlation[
            "comparison"
        ].eq(
            "HypA_vs_McrA_raw"
        )
    ].iloc[
        0
    ]
    exact_partial = exact_correlation[
        exact_correlation[
            "comparison"
        ].eq(
            "HypA_vs_McrA_controlling_species_distance"
        )
    ].iloc[
        0
    ]

    key_rows = [
        (
            "K04651_HypA_families",
            2,
        ),
        (
            "canonical_OG0000680_proteins",
            int(
                genome_copy[
                    "OG0000680"
                ].sum()
            ),
        ),
        (
            "MCRII_linked_OG0002535_proteins",
            int(
                genome_copy[
                    "OG0002535"
                ].sum()
            ),
        ),
        (
            "linked_genomes_with_both_HypA_paralogs",
            int(
                genome_copy[
                    "HypA_copy_architecture"
                ].eq(
                    "CANONICAL_PLUS_MCRII_LINKED"
                ).sum()
            ),
        ),
        (
            "linked_HypA_haplotypes",
            int(
                linked_feature[
                    "haplotypes"
                ]
            ),
        ),
        (
            "linked_HypA_median_cysteine_count",
            float(
                linked_feature[
                    "cysteine_count_median"
                ]
            ),
        ),
        (
            "between_HypA_orthogroup_identity_median",
            float(
                identity_between[
                    "identity_median"
                ]
            ),
        ),
        (
            "linked_HypA_species_tree_Fitch_changes",
            int(
                origin_linked[
                    "Fitch_minimum_changes"
                ]
            ),
        ),
        (
            "linked_HypA_MRCA_descendant_tips",
            int(
                origin_linked[
                    "MRCA_descendant_tips"
                ]
            ),
        ),
        (
            "linked_HypA_MRCA_positive_purity",
            float(
                origin_linked[
                    "MRCA_positive_purity"
                ]
            ),
        ),
        (
            "linked_HypA_Dollo_one_gain_losses",
            int(
                origin_linked[
                    "Dollo_one_gain_implied_losses"
                ]
            ),
        ),
        (
            "linked_HypA_positive_islands",
            int(
                origin_linked[
                    "maximal_pure_positive_islands"
                ]
            ),
        ),
        (
            "HypA_McrA_exact_raw_rho",
            float(
                exact_raw[
                    "Spearman_rho"
                ]
            ),
        ),
        (
            "HypA_McrA_exact_raw_p",
            float(
                exact_raw[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "HypA_McrA_exact_partial_rho",
            float(
                exact_partial[
                    "Spearman_rho"
                ]
            ),
        ),
        (
            "HypA_McrA_exact_partial_p",
            float(
                exact_partial[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "intergenic_length_median_bp",
            float(
                regulatory_registry[
                    "intergenic_length_bp"
                ].median()
            ),
        ),
        (
            "all_eight_corrected_synteny_signatures_valid",
            bool(
                corrected_synteny[
                    "corrected_core_signature"
                ].isin(
                    [
                        "HypA|mcrB|mcrD|mcrG|mcrA",
                        "HypA|mcrB|mcrDG_fusion|mcrA",
                    ]
                ).all()
            ),
        ),
    ]
    write_metrics(
        summary_dir
        / "phase10h_key_findings_v01.tsv",
        key_rows,
    )

    interpretation = """# Phase 10H interpretation framework v01

## HypA capacity versus HypA paralog recruitment

The canonical K04651 family OG0000680 is widespread, whereas all
sixteen OG0002535-positive genomes also contain OG0000680.
Therefore OG0002535 represents an additional HypA-like paralog, not
replacement of the canonical HypA system.

The preferred wording is:

`an additional HypA-like paralog was integrated upstream of MCRII`

rather than:

`MCRII genomes gained HypA capacity`.

## Ancestral origin

Eight ANI clusters with the same physical architecture do not
necessarily represent eight independent integrations. The
species-tree MRCA purity, Fitch score and one-gain implied-loss count
must be used to distinguish:

- one ancestral integration followed by vertical inheritance;
- one integration followed by losses;
- multiple phylogenetically separated positive islands.

Only the last pattern supports recurrent independent recruitment.

## HypA-McrA concordance

Exact 8! label permutation replaces the previous Monte Carlo
estimate. Even a significant species-distance-controlled
correlation remains a small-sample evolutionary-concordance result.
It does not prove physical interaction, cotransfer or direct
coevolution.

## Regulatory architecture

The approximately 1-kb or longer HypA-mcrB intergenic interval is
too long to assume a single uninterrupted operon solely from gene
orientation. Sequence conservation of the full interval and the
separate HypA and mcrB upstream windows should guide subsequent
promoter-motif analysis.

## Hmd/FeGP module

The Hmd/FeGP pathway is enriched in the broader MCRII background.
The within-MCRII comparison tests whether this metabolic module is
specifically coupled to the linked HypA paralog or represents an
independent lineage-level adaptation.

## Next phase

Phase 10I should proceed to structure and promoter analysis only
after the ancestral-origin result is known:

- one ancestral gain: emphasize conserved vertical inheritance;
- multiple positive islands: test recurrent locus recruitment;
- high regulatory conservation: run archaeal promoter/BRE/TATA
  motif discovery;
- strong HypA paralog divergence: model both canonical and linked
  HypA structures, not OG0002535 alone.
"""

    (
        summary_dir
        / "phase10h_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "K04651_haplotypes",
            len(
                hap_registry
            ),
        ),
        (
            "canonical_HypA_haplotypes",
            int(
                hap_registry[
                    "family_id"
                ].eq(
                    "OG0000680"
                ).sum()
            ),
        ),
        (
            "linked_HypA_haplotypes",
            int(
                hap_registry[
                    "family_id"
                ].eq(
                    "OG0002535"
                ).sum()
            ),
        ),
        (
            "linked_genomes_with_both_copies",
            int(
                genome_copy[
                    "HypA_copy_architecture"
                ].eq(
                    "CANONICAL_PLUS_MCRII_LINKED"
                ).sum()
            ),
        ),
        (
            "species_tree_traits",
            len(
                trait_summary
            ),
        ),
        (
            "exact_label_permutations",
            int(
                exact_correlation[
                    "exact_permutations"
                ].iloc[
                    0
                ]
            ),
        ),
        (
            "conditional_KO_tests",
            len(
                conditional_ko
            ),
        ),
        (
            "conditional_module_tests",
            len(
                conditional_burden
            ),
        ),
        (
            "regulatory_alignments",
            len(
                regulatory_summary
            ),
        ),
        (
            "corrected_synteny_loci",
            len(
                corrected_synteny
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10h_HypA_paralog_origin_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "all_linked_genomes_have_both_HypA_copies": (
            int(
                genome_copy[
                    "HypA_copy_architecture"
                ].eq(
                    "CANONICAL_PLUS_MCRII_LINKED"
                ).sum()
            )
            == 16
        ),
        "exact_8factorial_permutations_complete": (
            int(
                exact_correlation[
                    "exact_permutations"
                ].iloc[
                    0
                ]
            )
            == math.factorial(
                8
            )
        ),
        "three_species_tree_traits_completed": (
            len(
                trait_summary
            )
            == 3
        ),
        "eight_regulatory_sequences_aligned": (
            regulatory_summary[
                "sequences"
            ].eq(
                8
            ).all()
        ),
        "eight_corrected_synteny_loci": (
            len(
                corrected_synteny
            )
            == 8
        ),
        "corrected_signatures_valid": (
            bool(
                corrected_synteny[
                    "corrected_core_signature"
                ].isin(
                    [
                        "HypA|mcrB|mcrD|mcrG|mcrA",
                        "HypA|mcrB|mcrDG_fusion|mcrA",
                    ]
                ).all()
            )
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
        / "phase10h_expected_checks_v01.tsv",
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
            "Phase 10H checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10H key findings:"
    )

    for metric, value in (
        key_rows
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] HypA paralog origin, exact "
        "concordance and regulatory architecture "
        "analysis completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
