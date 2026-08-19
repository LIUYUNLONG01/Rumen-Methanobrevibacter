#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import csv
import itertools
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.stats import spearmanr


FAMILIES = [
    "OG0000155",
    "OG0000234",
    "OG0001650",
    "OG0002535",
]

FAMILY_LABELS = {
    "OG0000155": "VhcD_like",
    "OG0000234": "FdhB",
    "OG0001650": "Molybdop_Fe4S4",
    "OG0002535": "HypA_linked",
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
        ufboot = float(
            second
        )
    except ValueError:
        ufboot = None

    return (
        sh_alrt,
        ufboot,
    )


def monophyly_summary(
    tree: Phylo.BaseTree.Tree,
    linked_tips: set[str],
) -> dict[str, object]:
    all_tips = {
        tip.name
        for tip in tree.get_terminals()
    }

    if not linked_tips.issubset(
        all_tips
    ):
        missing = sorted(
            linked_tips
            - all_tips
        )
        raise RuntimeError(
            "Linked tips missing from tree: "
            + ", ".join(
                missing
            )
        )

    mrca = tree.common_ancestor(
        list(
            linked_tips
        )
    )
    descendants = {
        tip.name
        for tip in mrca.get_terminals()
    }
    sh_alrt, ufboot = parse_support(
        mrca
    )

    return {
        "tree_tips": len(
            all_tips
        ),
        "linked_tips": len(
            linked_tips
        ),
        "MRCA_descendant_tips": len(
            descendants
        ),
        "MRCA_linked_purity": (
            len(
                descendants
                & linked_tips
            )
            / len(
                descendants
            )
        ),
        "linked_copies_monophyletic": (
            descendants
            == linked_tips
        ),
        "MRCA_SH_aLRT": (
            sh_alrt
        ),
        "MRCA_UFBoot": (
            ufboot
        ),
        "MRCA_branch_length": (
            mrca.branch_length
        ),
    }


def unrooted_splits(
    tree: Phylo.BaseTree.Tree,
) -> set[frozenset[str]]:
    tips = {
        tip.name
        for tip in tree.get_terminals()
    }
    output = set()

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

        output.add(
            frozenset(
                canonical
            )
        )

    return output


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
    difference = (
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
            difference
        ),
        "normalized_RF": (
            len(
                difference
            )
            / denominator
            if denominator
            else 0.0
        ),
    }


def prune_species_tree(
    tree: Phylo.BaseTree.Tree,
    tip_to_cluster: dict[str, str],
    clusters: set[str],
) -> Phylo.BaseTree.Tree:
    reverse = {
        cluster: tip
        for tip, cluster in (
            tip_to_cluster.items()
        )
        if cluster in clusters
    }
    result = copy.deepcopy(
        tree
    )
    keep_tips = set(
        reverse.values()
    )

    for tip in list(
        result.get_terminals()
    ):
        if tip.name not in keep_tips:
            result.prune(
                tip
            )

    for tip in result.get_terminals():
        tip.name = tip_to_cluster[
            tip.name
        ]

    return result


def prune_tree(
    tree: Phylo.BaseTree.Tree,
    clusters: set[str],
) -> Phylo.BaseTree.Tree:
    result = copy.deepcopy(
        tree
    )

    for tip in list(
        result.get_terminals()
    ):
        if tip.name not in clusters:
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

    for permutation in itertools.permutations(
        order
    ):
        current = upper_triangle(
            second,
            list(
                permutation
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
        "patristic_Spearman_rho": float(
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
        / "12_linked_cassette_origin"
    )
    input_dir = (
        base
        / "01_inputs"
    )
    context_dir = (
        base
        / "02_global_context"
    )
    phylo_dir = (
        base
        / "03_phylogeny"
    )
    congruence_dir = (
        base
        / "04_tree_congruence"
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
        congruence_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    family_registry_path = (
        input_dir
        / "linked_cassette_family_registry_v01.tsv"
    )
    representative_path = (
        input_dir
        / "four_family_cluster_representatives_v01.tsv"
    )
    spacing_path = (
        input_dir
        / "linked_8_locus_cassette_spacing_v01.tsv"
    )
    annotation_path = (
        input_dir
        / "linked_8_locus_cassette_functional_annotations_v01.tsv"
    )
    cassette_occurrence_path = (
        context_dir
        / "global_four_gene_cassette_occurrences_v01.tsv"
    )
    triple_occurrence_path = (
        context_dir
        / "global_electron_transfer_triple_occurrences_v01.tsv"
    )
    mcrab_tree_path = (
        input_dir
        / "MCRII_15_McrAB_tree_v01.treefile"
    )
    species_tree_path = (
        input_dir
        / "Methanobrevibacter146_species_tree_v01.treefile"
    )

    for path in (
        family_registry_path,
        representative_path,
        spacing_path,
        annotation_path,
        cassette_occurrence_path,
        triple_occurrence_path,
        mcrab_tree_path,
        species_tree_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required Phase 10J input missing: "
                f"{path}"
            )

    family_registry = read_tsv(
        family_registry_path
    )
    representatives = read_tsv(
        representative_path,
        dtype=str,
    )
    spacing = read_tsv(
        spacing_path
    )
    annotations = read_tsv(
        annotation_path
    )
    cassette_occurrences = read_tsv(
        cassette_occurrence_path
    )
    triples = read_tsv(
        triple_occurrence_path
    )

    linked_clusters = set(
        spacing[
            "cluster_id"
        ]
    )
    order = sorted(
        linked_clusters
    )

    if len(
        linked_clusters
    ) != 8:
        raise SystemExit(
            "Expected eight linked clusters"
        )

    monophyly_rows = []

    for family_id in FAMILIES:
        tree = Phylo.read(
            phylo_dir
            / f"{family_id}_all_cluster_tree_v01.treefile",
            "newick",
        )
        result = monophyly_summary(
            tree,
            linked_clusters,
        )
        monophyly_rows.append(
            {
                "family_id": (
                    family_id
                ),
                "family_label": (
                    FAMILY_LABELS[
                        family_id
                    ]
                ),
                **result,
            }
        )

    monophyly = pd.DataFrame(
        monophyly_rows
    )
    monophyly.to_csv(
        congruence_dir
        / "linked_copy_monophyly_by_family_v01.tsv",
        sep="\t",
        index=False,
    )

    linked_trees = {
        family_id: Phylo.read(
            phylo_dir
            / f"{family_id}_8_linked_tree_v01.treefile",
            "newick",
        )
        for family_id in FAMILIES
    }
    linked_trees[
        "cassette_concat"
    ] = Phylo.read(
        phylo_dir
        / "linked_four_gene_cassette_tree_v01.treefile",
        "newick",
    )

    mcrab = Phylo.read(
        mcrab_tree_path,
        "newick",
    )
    linked_trees[
        "McrAB"
    ] = prune_tree(
        mcrab,
        linked_clusters,
    )

    species_full = Phylo.read(
        species_tree_path,
        "newick",
    )
    # Obtain species-tree tip mapping from the Phase 10I registry.
    phase10i_registry = read_tsv(
        analysis
        / "20_rumen_pangenome"
        / "11_MCRII_locus_transfer"
        / "01_inputs"
        / "MCRII_15_locus_representatives_v01.tsv",
        dtype=str,
    )
    tip_to_cluster = dict(
        zip(
            phase10i_registry[
                "species_tree_tip"
            ],
            phase10i_registry[
                "cluster_id"
            ],
        )
    )
    linked_trees[
        "species"
    ] = prune_species_tree(
        species_full,
        tip_to_cluster,
        linked_clusters,
    )

    for name, tree in linked_trees.items():
        tips = {
            tip.name
            for tip in tree.get_terminals()
        }

        if tips != linked_clusters:
            raise SystemExit(
                f"{name} tree does not contain the same "
                "eight linked clusters"
            )

    comparison_rows = []

    for first_name, second_name in itertools.combinations(
        linked_trees,
        2,
    ):
        first = linked_trees[
            first_name
        ]
        second = linked_trees[
            second_name
        ]
        rf = normalized_rf(
            first,
            second,
        )
        first_distance = patristic_matrix(
            first,
            order,
        )
        second_distance = patristic_matrix(
            second,
            order,
        )
        exact = exact_distance_permutation(
            first_distance,
            second_distance,
            order,
        )
        comparison_rows.append(
            {
                "tree_1": (
                    first_name
                ),
                "tree_2": (
                    second_name
                ),
                **rf,
                **exact,
            }
        )

    comparisons = pd.DataFrame(
        comparison_rows
    )
    comparisons.to_csv(
        congruence_dir
        / "linked_cassette_tree_congruence_v01.tsv",
        sep="\t",
        index=False,
    )

    # Summarize the stable gene order and spacing.
    position_columns = [
        "OG0000155_position_bp",
        "OG0000234_position_bp",
        "OG0001650_position_bp",
        "OG0002535_position_bp",
    ]
    spacing_summary_rows = []

    for column in position_columns:
        values = pd.to_numeric(
            spacing[
                column
            ],
            errors="coerce",
        )
        spacing_summary_rows.append(
            {
                "feature": column.replace(
                    "_position_bp",
                    ""
                ),
                "median_position_from_mcrB_bp": float(
                    values.median()
                ),
                "minimum_position_bp": float(
                    values.min()
                ),
                "maximum_position_bp": float(
                    values.max()
                ),
                "range_bp": float(
                    values.max()
                    - values.min()
                ),
            }
        )

    spacing_summary = pd.DataFrame(
        spacing_summary_rows
    )
    spacing_summary.to_csv(
        summary_dir
        / "linked_cassette_position_conservation_v01.tsv",
        sep="\t",
        index=False,
    )

    # Mobility-marker scan in the eight annotated linked neighborhoods.
    searchable_columns = [
        column
        for column in (
            "KO_definition",
            "Pfam_description",
            "title",
            "functional_label_v01",
        )
        if column in annotations.columns
    ]
    pattern = re.compile(
        (
            r"transpos|integrase|recombinase|"
            r"insertion sequence|mobile element|"
            r"resolvase|excisionase|site-specific"
        ),
        flags=re.IGNORECASE,
    )
    mobility_mask = pd.Series(
        False,
        index=annotations.index,
    )

    for column in searchable_columns:
        mobility_mask |= annotations[
            column
        ].astype(
            str
        ).str.contains(
            pattern,
            na=False,
        )

    mobility = annotations[
        mobility_mask
    ].copy()
    mobility.to_csv(
        summary_dir
        / "linked_neighborhood_mobility_marker_hits_v01.tsv",
        sep="\t",
        index=False,
    )

    triple_genomes = (
        triples[
            "analysis_id"
        ].nunique()
        if not triples.empty
        else 0
    )
    triple_clusters = 0

    if (
        not triples.empty
        and "cluster_id"
        in cassette_occurrences.columns
    ):
        triple_clusters = cassette_occurrences[
            "cluster_id"
        ].nunique()

    quadruple = (
        cassette_occurrences[
            cassette_occurrences[
                "quadruple_cassette_present"
            ].map(
                bool_value
            )
        ]
        if not cassette_occurrences.empty
        else cassette_occurrences
    )
    mcrii_linked = (
        cassette_occurrences[
            cassette_occurrences[
                "MCRII_linked_cassette"
            ].map(
                bool_value
            )
        ]
        if not cassette_occurrences.empty
        else cassette_occurrences
    )

    cassette_context_summary = pd.DataFrame(
        [
            {
                "context_class": (
                    "electron_transfer_triple"
                ),
                "occurrences": len(
                    triples
                ),
                "genomes": (
                    triple_genomes
                ),
                "ANI_clusters": (
                    triple_clusters
                ),
            },
            {
                "context_class": (
                    "triple_plus_linked_HypA"
                ),
                "occurrences": len(
                    quadruple
                ),
                "genomes": (
                    quadruple[
                        "analysis_id"
                    ].nunique()
                    if not quadruple.empty
                    else 0
                ),
                "ANI_clusters": (
                    quadruple[
                        "cluster_id"
                    ].nunique()
                    if (
                        not quadruple.empty
                        and "cluster_id"
                        in quadruple.columns
                    )
                    else 0
                ),
            },
            {
                "context_class": (
                    "MCRII_linked_four_gene_cassette"
                ),
                "occurrences": len(
                    mcrii_linked
                ),
                "genomes": (
                    mcrii_linked[
                        "analysis_id"
                    ].nunique()
                    if not mcrii_linked.empty
                    else 0
                ),
                "ANI_clusters": (
                    mcrii_linked[
                        "cluster_id"
                    ].nunique()
                    if (
                        not mcrii_linked.empty
                        and "cluster_id"
                        in mcrii_linked.columns
                    )
                    else 0
                ),
            },
        ]
    )
    cassette_context_summary.to_csv(
        summary_dir
        / "global_cassette_context_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    cassette_row = comparisons[
        (
            comparisons[
                "tree_1"
            ].eq(
                "cassette_concat"
            )
            & comparisons[
                "tree_2"
            ].eq(
                "McrAB"
            )
        )
        | (
            comparisons[
                "tree_2"
            ].eq(
                "cassette_concat"
            )
            & comparisons[
                "tree_1"
            ].eq(
                "McrAB"
            )
        )
    ].iloc[
        0
    ]
    species_row = comparisons[
        (
            comparisons[
                "tree_1"
            ].eq(
                "cassette_concat"
            )
            & comparisons[
                "tree_2"
            ].eq(
                "species"
            )
        )
        | (
            comparisons[
                "tree_2"
            ].eq(
                "cassette_concat"
            )
            & comparisons[
                "tree_1"
            ].eq(
                "species"
            )
        )
    ].iloc[
        0
    ]

    key_rows = [
        (
            "electron_transfer_triple_occurrences",
            len(
                triples
            ),
        ),
        (
            "electron_transfer_triple_genomes",
            triple_genomes,
        ),
        (
            "quadruple_cassette_occurrences",
            len(
                quadruple
            ),
        ),
        (
            "MCRII_linked_cassette_occurrences",
            len(
                mcrii_linked
            ),
        ),
        (
            "families_with_monophyletic_linked_copies",
            int(
                monophyly[
                    "linked_copies_monophyletic"
                ].map(
                    bool_value
                ).sum()
            ),
        ),
        (
            "families_with_linked_MRCA_purity_1",
            int(
                pd.to_numeric(
                    monophyly[
                        "MRCA_linked_purity"
                    ],
                    errors="coerce",
                ).eq(
                    1.0
                ).sum()
            ),
        ),
        (
            "cassette_concat_vs_McrAB_normalized_RF",
            float(
                cassette_row[
                    "normalized_RF"
                ]
            ),
        ),
        (
            "cassette_concat_vs_McrAB_distance_rho",
            float(
                cassette_row[
                    "patristic_Spearman_rho"
                ]
            ),
        ),
        (
            "cassette_concat_vs_McrAB_exact_p",
            float(
                cassette_row[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "cassette_concat_vs_species_normalized_RF",
            float(
                species_row[
                    "normalized_RF"
                ]
            ),
        ),
        (
            "cassette_concat_vs_species_distance_rho",
            float(
                species_row[
                    "patristic_Spearman_rho"
                ]
            ),
        ),
        (
            "cassette_concat_vs_species_exact_p",
            float(
                species_row[
                    "exact_two_sided_p"
                ]
            ),
        ),
        (
            "linked_neighborhood_mobility_marker_hits",
            len(
                mobility
            ),
        ),
        (
            "all_8_loci_have_divergent_orientation",
            bool(
                spacing[
                    "opposite_transcriptional_orientation"
                ].map(
                    bool_value
                ).all()
            ),
        ),
    ]
    write_metrics(
        summary_dir
        / "phase10j_key_findings_v01.tsv",
        key_rows,
    )

    interpretation = """# Phase 10J interpretation framework v01

## Composite cassette definition

The linked MCRII region contains four non-MCR families with stable
order:

`VhcD-like <- FdhB <- molybdopterin-Fe4S4 | HypA -> MCRII`

The first three genes form a tightly spaced reverse-oriented
electron-transfer operon, whereas HypA is oriented toward mcrB.
This should be described as a composite cassette or bidirectional
module, not a single operon.

## Preassembled cassette versus local assembly

Evidence for a preassembled cassette includes:

- monophyly of the eight linked copies within each of the three
  widespread background families;
- strong congruence among the four linked-copy gene trees;
- a well-supported concatenated cassette tree;
- conserved spacing and orientation;
- quadruple cassette occurrences outside MCRII contexts.

Evidence for repeated local assembly includes:

- linked copies of VhcD-like, FdhB or the Fe4S4-domain protein being
  polyphyletic among widespread background copies;
- poor congruence among the four linked-copy trees;
- the electron-transfer triple being common without linked HypA;
- variable cassette boundaries and lack of mobility-associated
  genes.

## Relationship to MCRII

Phase 10I showed that linked presence is not clustered on the McrAB
tree. Therefore the entire MCRII core was not simply inherited with
the cassette as one ancestral block.

If the four-gene cassette tree is internally coherent but distinct
from McrAB and species trees, the preferred model is repeated
integration of a mobile or transferable cassette upstream of
different MCRII loci.

If the cassette tree closely follows McrAB, repeated losses or
within-MCRII transfer remain alternatives.

## Functional language

The upstream genes support an electron-transfer/formate-hydrogenase
interpretation, but only OG0000155, OG0000234 and OG0002535 have
high-confidence KO assignments. OG0001650 should remain:

`molybdopterin oxidoreductase Fe4S4-domain protein`

until catalytic-subunit identity is supported by additional domain
or structure evidence.

## Next phase

After cassette origin is resolved:

- coherent transferred cassette: reconstruct nucleotide transfer
  boundaries and junction motifs;
- locally assembled cassette: analyse the divergent promoter region
  between OG0001650 and HypA;
- both models: compare canonical and linked HypA structures and
  prioritize linked/unlinked MCRII isolates for expression and
  metal-dependence experiments.
"""

    (
        summary_dir
        / "phase10j_interpretation_framework_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "family_monophyly_tests",
            len(
                monophyly
            ),
        ),
        (
            "eight_tip_tree_comparisons",
            len(
                comparisons
            ),
        ),
        (
            "exact_permutations_per_comparison",
            math.factorial(
                8
            ),
        ),
        (
            "spacing_loci",
            len(
                spacing
            ),
        ),
        (
            "mobility_marker_hits",
            len(
                mobility
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10j_linked_cassette_origin_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "four_family_monophyly_tests": (
            len(
                monophyly
            )
            == 4
        ),
        "seven_eight_tip_trees_compared": (
            len(
                linked_trees
            )
            == 7
        ),
        "all_pairwise_tree_comparisons": (
            len(
                comparisons
            )
            == math.comb(
                7,
                2,
            )
        ),
        "all_exact_8factorial_tests_complete": (
            comparisons[
                "exact_permutations"
            ].eq(
                math.factorial(
                    8
                )
            ).all()
        ),
        "eight_spacing_loci": (
            len(
                spacing
            )
            == 8
        ),
        "all_eight_divergent_orientation": (
            spacing[
                "opposite_transcriptional_orientation"
            ].map(
                bool_value
            ).all()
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
        / "phase10j_expected_checks_v01.tsv",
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
            "Phase 10J checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10J key findings:"
    )

    for metric, value in key_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Linked cassette origin and "
        "tree-congruence analysis completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
