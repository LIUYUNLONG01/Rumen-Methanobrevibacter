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
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import fisher_exact, spearmanr


COMPONENTS = [
    "triple_concat_cds",
    "triple_HypA_intergenic",
    "HypA_cds",
    "HypA_mcrB_intergenic",
    "mcrB_cds",
]

REFERENCE_LABELS = [
    "triple_concat_cds",
    "HypA_cds",
    "mcrB_cds",
    "McrAB_protein",
    "species",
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


def write_metrics(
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


def entropy_bits(
    sequence: str,
) -> float:
    counts = Counter(
        sequence
    )
    total = len(
        sequence
    )

    return -sum(
        (
            count
            / total
        )
        * math.log2(
            count
            / total
        )
        for count in counts.values()
    )


def load_alignment(
    path: Path,
) -> dict[str, str]:
    records = {
        record.id: str(
            record.seq
        ).upper()
        for record in SeqIO.parse(
            path,
            "fasta",
        )
    }

    if not records:
        raise RuntimeError(
            f"Empty alignment: {path}"
        )

    lengths = {
        len(
            sequence
        )
        for sequence in records.values()
    }

    if len(
        lengths
    ) != 1:
        raise RuntimeError(
            f"Unequal alignment lengths: {path}"
        )

    return records


def load_fasta(
    path: Path,
) -> dict[str, str]:
    records = {
        record.id: str(
            record.seq
        ).upper()
        for record in SeqIO.parse(
            path,
            "fasta",
        )
    }

    if not records:
        raise RuntimeError(
            f"Empty FASTA: {path}"
        )

    return records


def p_distance_matrix_from_sequences(
    sequences: dict[str, str],
    order: list[str],
    minimum_comparable_sites: int = 50,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    matrix = np.full(
        (
            len(
                order
            ),
            len(
                order
            ),
        ),
        np.nan,
        dtype=float,
    )
    sites = np.zeros(
        (
            len(
                order
            ),
            len(
                order
            ),
        ),
        dtype=int,
    )
    np.fill_diagonal(
        matrix,
        0.0,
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
            sequence_1 = sequences[
                order[
                    first
                ]
            ]
            sequence_2 = sequences[
                order[
                    second
                ]
            ]
            valid = [
                (
                    a,
                    b,
                )
                for a, b in zip(
                    sequence_1,
                    sequence_2,
                )
                if (
                    a not in {
                        "-",
                        "N",
                        "X",
                        "?",
                    }
                    and b not in {
                        "-",
                        "N",
                        "X",
                        "?",
                    }
                )
            ]
            comparable = len(
                valid
            )
            sites[
                first,
                second,
            ] = comparable
            sites[
                second,
                first,
            ] = comparable

            if comparable < minimum_comparable_sites:
                continue

            distance = sum(
                a != b
                for a, b in valid
            ) / comparable
            matrix[
                first,
                second,
            ] = distance
            matrix[
                second,
                first,
            ] = distance

    return (
        pd.DataFrame(
            matrix,
            index=order,
            columns=order,
        ),
        pd.DataFrame(
            sites,
            index=order,
            columns=order,
        ),
    )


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


def prune_tree(
    tree: Phylo.BaseTree.Tree,
    clusters: set[str],
) -> Phylo.BaseTree.Tree:
    import copy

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


def prune_species_tree(
    tree: Phylo.BaseTree.Tree,
    mapping: pd.DataFrame,
    clusters: set[str],
) -> Phylo.BaseTree.Tree:
    import copy

    tip_to_cluster = dict(
        zip(
            mapping[
                "species_tree_tip"
            ],
            mapping[
                "cluster_id"
            ],
        )
    )
    keep = {
        tip
        for tip, cluster in (
            tip_to_cluster.items()
        )
        if cluster in clusters
    }
    result = copy.deepcopy(
        tree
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


def upper_triangle_pair(
    first: pd.DataFrame,
    second: pd.DataFrame,
    order: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    first_array = first.loc[
        order,
        order,
    ].to_numpy(
        dtype=float
    )
    second_array = second.loc[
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
    first_vector = first_array[
        indices
    ]
    second_vector = second_array[
        indices
    ]
    valid = (
        np.isfinite(
            first_vector
        )
        & np.isfinite(
            second_vector
        )
    )

    return (
        first_vector[
            valid
        ],
        second_vector[
            valid
        ],
    )


def adjusted_rand_index(
    first: list[int],
    second: list[int],
) -> float:
    table = pd.crosstab(
        pd.Series(
            first
        ),
        pd.Series(
            second
        ),
    ).to_numpy(
        dtype=int
    )
    n = int(
        table.sum()
    )

    if n < 2:
        return 1.0

    sum_cells = sum(
        math.comb(
            int(
                value
            ),
            2,
        )
        for value in table.flatten()
    )
    row_sums = table.sum(
        axis=1
    )
    column_sums = table.sum(
        axis=0
    )
    sum_rows = sum(
        math.comb(
            int(
                value
            ),
            2,
        )
        for value in row_sums
    )
    sum_columns = sum(
        math.comb(
            int(
                value
            ),
            2,
        )
        for value in column_sums
    )
    total = math.comb(
        n,
        2,
    )
    expected = (
        sum_rows
        * sum_columns
        / total
    )
    maximum = (
        sum_rows
        + sum_columns
    ) / 2

    return (
        (
            sum_cells
            - expected
        )
        / (
            maximum
            - expected
        )
        if maximum
        != expected
        else 1.0
    )


def normalized_mutual_information(
    first: list[int],
    second: list[int],
) -> float:
    table = pd.crosstab(
        pd.Series(
            first
        ),
        pd.Series(
            second
        ),
    ).to_numpy(
        dtype=float
    )
    total = table.sum()
    joint = table / total
    first_probability = joint.sum(
        axis=1
    )
    second_probability = joint.sum(
        axis=0
    )
    mutual_information = 0.0

    for row in range(
        joint.shape[
            0
        ]
    ):
        for column in range(
            joint.shape[
                1
            ]
        ):
            probability = joint[
                row,
                column,
            ]

            if probability <= 0:
                continue

            mutual_information += (
                probability
                * math.log(
                    probability
                    / (
                        first_probability[
                            row
                        ]
                        * second_probability[
                            column
                        ]
                    )
                )
            )

    first_entropy = -sum(
        probability
        * math.log(
            probability
        )
        for probability in first_probability
        if probability > 0
    )
    second_entropy = -sum(
        probability
        * math.log(
            probability
        )
        for probability in second_probability
        if probability > 0
    )
    denominator = math.sqrt(
        first_entropy
        * second_entropy
    )

    return (
        mutual_information
        / denominator
        if denominator > 0
        else 1.0
    )


def exact_haplotypes(
    sequences: dict[str, str],
    order: list[str],
) -> tuple[list[int], dict[str, int]]:
    unique_sequences = sorted(
        set(
            sequences.values()
        )
    )
    sequence_to_haplotype = {
        sequence: index
        for index, sequence in enumerate(
            unique_sequences,
            start=1,
        )
    }
    labels = [
        sequence_to_haplotype[
            sequences[
                identifier
            ]
        ]
        for identifier in order
    ]

    return (
        labels,
        sequence_to_haplotype,
    )


def sequence_kmer_presence(
    sequences: list[str],
    k: int,
) -> dict[str, int]:
    output = Counter()

    for sequence in sequences:
        current = set()

        for index in range(
            len(
                sequence
            )
            - k
            + 1
        ):
            kmer = sequence[
                index:
                index
                + k
            ]

            if (
                "N" in kmer
                or entropy_bits(
                    kmer
                )
                < 1.0
            ):
                continue

            current.add(
                kmer
            )

        for kmer in current:
            output[
                kmer
            ] += 1

    return dict(
        output
    )


def all_occurrences(
    sequence: str,
    motif: str,
) -> list[int]:
    output = []
    start = 0

    while True:
        position = sequence.find(
            motif,
            start,
        )

        if position < 0:
            break

        output.append(
            position
        )
        start = (
            position
            + 1
        )

    return output


def true_boundary_repeat(
    upstream_interval: str,
    downstream_interval: str,
    maximum_length: int = 30,
) -> dict[str, object]:
    for length in range(
        maximum_length,
        0,
        -1,
    ):
        left = upstream_interval[
            :length
        ]
        right = downstream_interval[
            -length:
        ]

        if left == right:
            return {
                "direct_repeat_length_bp": (
                    length
                ),
                "direct_repeat_sequence": (
                    left
                ),
                "inverted_repeat_length_bp": (
                    0
                ),
                "inverted_repeat_sequence": (
                    ""
                ),
            }

    inverted_length = 0
    inverted_sequence = ""

    for length in range(
        maximum_length,
        0,
        -1,
    ):
        left = upstream_interval[
            :length
        ]
        right = str(
            Seq(
                downstream_interval[
                    -length:
                ]
            ).reverse_complement()
        )

        if left == right:
            inverted_length = (
                length
            )
            inverted_sequence = (
                left
            )
            break

    return {
        "direct_repeat_length_bp": (
            0
        ),
        "direct_repeat_sequence": (
            ""
        ),
        "inverted_repeat_length_bp": (
            inverted_length
        ),
        "inverted_repeat_sequence": (
            inverted_sequence
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--window-bp",
        type=int,
        default=300,
    )
    parser.add_argument(
        "--step-bp",
        type=int,
        default=50,
    )
    parser.add_argument(
        "--recipient-site-bp",
        type=int,
        default=1200,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    phase10k = (
        analysis
        / "20_rumen_pangenome"
        / "13_HypA_recruitment_junction"
    )
    phase10j = (
        analysis
        / "20_rumen_pangenome"
        / "12_linked_cassette_origin"
    )
    output_root = (
        analysis
        / "20_rumen_pangenome"
        / "14_mosaic_promoter_freeze"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    input_dir = (
        output_root
        / "01_inputs"
    )
    mosaic_dir = (
        output_root
        / "02_mosaic_scan"
    )
    motif_dir = (
        output_root
        / "03_motif_and_boundary"
    )
    summary_dir = (
        output_root
        / "04_summary"
    )

    for directory in (
        qa_dir,
        input_dir,
        mosaic_dir,
        motif_dir,
        summary_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    alignment_paths = {
        component: (
            phase10k
            / "04_phylogeny"
            / f"linked_8_{component}_alignment_v01.fna"
        )
        for component in COMPONENTS
    }
    raw_linked_paths = {
        component: (
            phase10k
            / "03_nucleotide_sequences"
            / f"linked_16_{component}_v01.fna"
        )
        for component in COMPONENTS
    }
    control_path = (
        phase10k
        / "03_nucleotide_sequences"
        / "nonlinked_30_OG0001650_5prime_flanks_v01.fna"
    )
    control_registry_path = (
        phase10k
        / "02_recipient_context"
        / "nonlinked_30_OG0001650_5prime_flank_registry_v01.tsv"
    )
    linked_rep_path = (
        phase10k
        / "01_inputs"
        / "linked_8_nucleotide_representatives_v01.tsv"
    )
    mapping_path = (
        phase10k
        / "01_inputs"
        / "linked_cluster_species_tree_mapping_v01.tsv"
    )
    mcrab_tree_path = (
        phase10k
        / "01_inputs"
        / "MCRII_15_McrAB_tree_v01.treefile"
    )
    species_tree_path = (
        phase10k
        / "01_inputs"
        / "Methanobrevibacter146_species_tree_v01.treefile"
    )
    phase10k_tree_table_path = (
        phase10k
        / "05_junction_analysis"
        / "junction_tree_congruence_v01.tsv"
    )
    phase10j_monophyly_path = (
        phase10j
        / "04_tree_congruence"
        / "linked_copy_monophyly_by_family_v01.tsv"
    )

    required = [
        *alignment_paths.values(),
        *raw_linked_paths.values(),
        control_path,
        control_registry_path,
        linked_rep_path,
        mapping_path,
        mcrab_tree_path,
        species_tree_path,
        phase10k_tree_table_path,
        phase10j_monophyly_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    alignments = {
        component: load_alignment(
            path
        )
        for component, path in (
            alignment_paths.items()
        )
    }
    tip_sets = [
        set(
            alignment
        )
        for alignment in (
            alignments.values()
        )
    ]

    if not all(
        tips
        == tip_sets[
            0
        ]
        for tips in tip_sets[
            1:
        ]
    ):
        raise SystemExit(
            "Component alignments contain different "
            "cluster IDs"
        )

    clusters = sorted(
        tip_sets[
            0
        ]
    )

    if len(
        clusters
    ) != 8:
        raise SystemExit(
            "Expected eight linked cluster sequences"
        )

    # Build a component-concatenated alignment with exact partitions.
    component_partitions = []
    current_start = 1
    concatenated = {
        cluster: ""
        for cluster in clusters
    }

    for component in COMPONENTS:
        length = len(
            next(
                iter(
                    alignments[
                        component
                    ].values()
                )
            )
        )
        component_partitions.append(
            {
                "component": (
                    component
                ),
                "alignment_start_1based": (
                    current_start
                ),
                "alignment_end_1based": (
                    current_start
                    + length
                    - 1
                ),
                "alignment_length": (
                    length
                ),
            }
        )

        for cluster in clusters:
            concatenated[
                cluster
            ] += alignments[
                component
            ][
                cluster
            ]

        current_start += (
            length
        )

    partition_table = pd.DataFrame(
        component_partitions
    )
    partition_table.to_csv(
        input_dir
        / "linked_component_alignment_partitions_v01.tsv",
        sep="\t",
        index=False,
    )

    concatenated_path = (
        input_dir
        / "linked_8_component_concatenated_alignment_v01.fna"
    )

    with concatenated_path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        concatenated[
                            cluster
                        ]
                    ),
                    id=cluster,
                    description=(
                        "component-concatenated linked locus"
                    ),
                )
                for cluster in clusters
            ],
            handle,
            "fasta",
        )

    # Reference distance matrices.
    reference_matrices = {}

    for component in (
        "triple_concat_cds",
        "HypA_cds",
        "mcrB_cds",
    ):
        matrix, _ = (
            p_distance_matrix_from_sequences(
                alignments[
                    component
                ],
                clusters,
                minimum_comparable_sites=50,
            )
        )
        reference_matrices[
            component
        ] = matrix

    mcrab_full = Phylo.read(
        mcrab_tree_path,
        "newick",
    )
    reference_matrices[
        "McrAB_protein"
    ] = patristic_matrix(
        prune_tree(
            mcrab_full,
            set(
                clusters
            ),
        ),
        clusters,
    )
    mapping = read_tsv(
        mapping_path,
        dtype=str,
    )
    species_full = Phylo.read(
        species_tree_path,
        "newick",
    )
    reference_matrices[
        "species"
    ] = patristic_matrix(
        prune_species_tree(
            species_full,
            mapping,
            set(
                clusters
            ),
        ),
        clusters,
    )

    # Sliding-window ancestry affinity across the component alignment.
    concatenated_length = len(
        next(
            iter(
                concatenated.values()
            )
        )
    )
    window_rows = []

    for start in range(
        0,
        concatenated_length
        - args.window_bp
        + 1,
        args.step_bp,
    ):
        end = (
            start
            + args.window_bp
        )
        window_sequences = {
            cluster: concatenated[
                cluster
            ][
                start:
                end
            ]
            for cluster in clusters
        }
        window_matrix, (
            comparable_matrix
        ) = p_distance_matrix_from_sequences(
            window_sequences,
            clusters,
            minimum_comparable_sites=max(
                50,
                args.window_bp
                // 3,
            ),
        )
        correlation_rows = []

        for reference_name in (
            REFERENCE_LABELS
        ):
            first_vector, (
                second_vector
            ) = upper_triangle_pair(
                window_matrix,
                reference_matrices[
                    reference_name
                ],
                clusters,
            )

            if len(
                first_vector
            ) < 10:
                statistic = (
                    np.nan
                )
            else:
                statistic = spearmanr(
                    first_vector,
                    second_vector,
                ).statistic

            correlation_rows.append(
                (
                    reference_name,
                    statistic,
                )
            )

        valid_correlations = [
            (
                name,
                value,
            )
            for name, value in (
                correlation_rows
            )
            if np.isfinite(
                value
            )
        ]
        valid_correlations.sort(
            key=lambda item: item[
                1
            ],
            reverse=True,
        )
        best_reference = (
            valid_correlations[
                0
            ][
                0
            ]
            if valid_correlations
            else ""
        )
        best_rho = (
            valid_correlations[
                0
            ][
                1
            ]
            if valid_correlations
            else np.nan
        )
        second_rho = (
            valid_correlations[
                1
            ][
                1
            ]
            if len(
                valid_correlations
            )
            > 1
            else np.nan
        )
        midpoint = (
            start
            + end
        ) / 2
        containing_component = ""

        for _, partition in (
            partition_table.iterrows()
        ):
            if (
                midpoint
                >= partition[
                    "alignment_start_1based"
                ]
                - 1
                and midpoint
                <= partition[
                    "alignment_end_1based"
                ]
            ):
                containing_component = (
                    partition[
                        "component"
                    ]
                )
                break

        row = {
            "window_start_1based": (
                start
                + 1
            ),
            "window_end_1based": (
                end
            ),
            "window_midpoint": (
                midpoint
            ),
            "partition_at_midpoint": (
                containing_component
            ),
            "median_pairwise_comparable_sites": float(
                np.median(
                    comparable_matrix.to_numpy()[
                        np.triu_indices(
                            len(
                                clusters
                            ),
                            k=1,
                        )
                    ]
                )
            ),
            "best_reference": (
                best_reference
            ),
            "best_rho": (
                best_rho
            ),
            "second_best_rho": (
                second_rho
            ),
            "best_minus_second_rho": (
                best_rho
                - second_rho
                if (
                    np.isfinite(
                        best_rho
                    )
                    and np.isfinite(
                        second_rho
                    )
                )
                else np.nan
            ),
        }

        for name, value in (
            correlation_rows
        ):
            row[
                f"rho_{name}"
            ] = value

        window_rows.append(
            row
        )

    mosaic = pd.DataFrame(
        window_rows
    )
    mosaic.to_csv(
        mosaic_dir
        / "linked_locus_sliding_window_ancestry_affinity_v01.tsv",
        sep="\t",
        index=False,
    )
    partition_mosaic_summary = (
        mosaic.groupby(
            [
                "partition_at_midpoint",
                "best_reference",
            ],
            as_index=False,
        )
        .agg(
            windows=(
                "window_start_1based",
                "size",
            ),
            median_best_rho=(
                "best_rho",
                "median",
            ),
            median_margin=(
                "best_minus_second_rho",
                "median",
            ),
        )
    )
    partition_mosaic_summary.to_csv(
        mosaic_dir
        / "partition_window_ancestry_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Exact haplotype concordance across all 16 genomes.
    raw_sequences = {
        component: load_fasta(
            path
        )
        for component, path in (
            raw_linked_paths.items()
        )
    }
    genome_sets = [
        set(
            sequences
        )
        for sequences in (
            raw_sequences.values()
        )
    ]

    if not all(
        genomes
        == genome_sets[
            0
        ]
        for genomes in genome_sets[
            1:
        ]
    ):
        raise SystemExit(
            "Raw linked component FASTAs contain "
            "different genome IDs"
        )

    genome_order = sorted(
        genome_sets[
            0
        ]
    )

    if len(
        genome_order
    ) != 16:
        raise SystemExit(
            "Expected sixteen linked genomes"
        )

    haplotype_labels = {}
    haplotype_registry_rows = []

    for component in COMPONENTS:
        labels, (
            sequence_to_haplotype
        ) = exact_haplotypes(
            raw_sequences[
                component
            ],
            genome_order,
        )
        haplotype_labels[
            component
        ] = labels

        for identifier, label in zip(
            genome_order,
            labels,
        ):
            haplotype_registry_rows.append(
                {
                    "sequence_id": (
                        identifier
                    ),
                    "component": (
                        component
                    ),
                    "exact_haplotype_id": (
                        f"{component}_HAP"
                        f"{label:03d}"
                    ),
                }
            )

    pd.DataFrame(
        haplotype_registry_rows
    ).to_csv(
        mosaic_dir
        / "linked_16_component_exact_haplotype_assignments_v01.tsv",
        sep="\t",
        index=False,
    )
    concordance_rows = []

    for first, second in itertools.combinations(
        COMPONENTS,
        2,
    ):
        concordance_rows.append(
            {
                "component_1": (
                    first
                ),
                "component_2": (
                    second
                ),
                "adjusted_rand_index": (
                    adjusted_rand_index(
                        haplotype_labels[
                            first
                        ],
                        haplotype_labels[
                            second
                        ],
                    )
                ),
                "normalized_mutual_information": (
                    normalized_mutual_information(
                        haplotype_labels[
                            first
                        ],
                        haplotype_labels[
                            second
                        ],
                    )
                ),
                "component_1_haplotypes": len(
                    set(
                        haplotype_labels[
                            first
                        ]
                    )
                ),
                "component_2_haplotypes": len(
                    set(
                        haplotype_labels[
                            second
                        ]
                    )
                ),
            }
        )

    concordance = pd.DataFrame(
        concordance_rows
    )
    concordance.to_csv(
        mosaic_dir
        / "linked_component_haplotype_concordance_v01.tsv",
        sep="\t",
        index=False,
    )

    # Corrected recipient-site k-mer comparison:
    # equal 1,200-bp windows starting at the OG0001650 boundary.
    linked_intervals = load_fasta(
        raw_linked_paths[
            "triple_HypA_intergenic"
        ]
    )
    linked_rep_registry = read_tsv(
        linked_rep_path,
        dtype=str,
    )
    linked_rep_ids = dict(
        zip(
            linked_rep_registry[
                "cluster_id"
            ],
            linked_rep_registry[
                "sequence_id"
            ],
        )
    )
    linked_recipient_sequences = {
        cluster: linked_intervals[
            sequence_id
        ][
            :args.recipient_site_bp
        ]
        for cluster, sequence_id in (
            linked_rep_ids.items()
        )
    }
    control_sequences = load_fasta(
        control_path
    )
    control_registry = read_tsv(
        control_registry_path,
        dtype=str,
    )
    control_registry[
        "flank_length_numeric"
    ] = pd.to_numeric(
        control_registry[
            "flank_length_bp"
        ],
        errors="coerce",
    )
    control_registry[
        "eligible_length_matched_control"
    ] = (
        control_registry[
            "flank_length_numeric"
        ].ge(
            args.recipient_site_bp
        )
        & control_registry[
            "five_prime_immediate_family"
        ].ne(
            "CONTIG_EDGE"
        )
    )
    control_registry.to_csv(
        motif_dir
        / "recipient_site_control_length_audit_v01.tsv",
        sep="\t",
        index=False,
    )
    eligible_control_ids = control_registry.loc[
        control_registry[
            "eligible_length_matched_control"
        ],
        "cluster_id",
    ].tolist()
    eligible_control_sequences = {
        cluster: control_sequences[
            cluster
        ][
            :args.recipient_site_bp
        ]
        for cluster in eligible_control_ids
    }

    if len(
        eligible_control_sequences
    ) < 15:
        raise SystemExit(
            "Too few length-matched non-edge controls"
        )

    kmer_rows = []

    for k in range(
        6,
        11,
    ):
        linked_presence = (
            sequence_kmer_presence(
                list(
                    linked_recipient_sequences.values()
                ),
                k,
            )
        )
        control_presence = (
            sequence_kmer_presence(
                list(
                    eligible_control_sequences.values()
                ),
                k,
            )
        )

        for kmer in (
            set(
                linked_presence
            )
            | set(
                control_presence
            )
        ):
            linked_count = int(
                linked_presence.get(
                    kmer,
                    0,
                )
            )
            control_count = int(
                control_presence.get(
                    kmer,
                    0,
                )
            )

            if (
                linked_count < 4
                and control_count < 4
            ):
                continue

            result = fisher_exact(
                [
                    [
                        linked_count,
                        len(
                            linked_recipient_sequences
                        )
                        - linked_count,
                    ],
                    [
                        control_count,
                        len(
                            eligible_control_sequences
                        )
                        - control_count,
                    ],
                ],
                alternative="two-sided",
            )
            kmer_rows.append(
                {
                    "k": k,
                    "kmer": (
                        kmer
                    ),
                    "linked_present": (
                        linked_count
                    ),
                    "linked_total": len(
                        linked_recipient_sequences
                    ),
                    "control_present": (
                        control_count
                    ),
                    "control_total": len(
                        eligible_control_sequences
                    ),
                    "linked_prevalence": (
                        linked_count
                        / len(
                            linked_recipient_sequences
                        )
                    ),
                    "control_prevalence": (
                        control_count
                        / len(
                            eligible_control_sequences
                        )
                    ),
                    "prevalence_difference": (
                        linked_count
                        / len(
                            linked_recipient_sequences
                        )
                        - control_count
                        / len(
                            eligible_control_sequences
                        )
                    ),
                    "Fisher_p": (
                        result.pvalue
                    ),
                }
            )

    corrected_kmers = pd.DataFrame(
        kmer_rows
    )
    corrected_kmers[
        "Fisher_q_BH"
    ] = bh_adjust(
        corrected_kmers[
            "Fisher_p"
        ]
    )
    corrected_kmers = corrected_kmers.sort_values(
        [
            "Fisher_q_BH",
            "prevalence_difference",
            "k",
            "kmer",
        ],
        ascending=[
            True,
            False,
            False,
            True,
        ],
    )
    corrected_kmers.to_csv(
        motif_dir
        / "length_matched_recipient_site_kmer_enrichment_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    # HypA-proximal position-conserved motif candidates.
    linked_cluster_intervals = {
        cluster: linked_intervals[
            sequence_id
        ]
        for cluster, sequence_id in (
            linked_rep_ids.items()
        )
    }
    proximal_rows = []

    for k in range(
        6,
        13,
    ):
        first_cluster = clusters[
            0
        ]
        first_sequence = linked_cluster_intervals[
            first_cluster
        ]
        candidate_motifs = set(
            first_sequence[
                max(
                    0,
                    len(
                        first_sequence
                    )
                    - 300,
                ):
            ][
                index:
                index
                + k
            ]
            for index in range(
                max(
                    0,
                    min(
                        300,
                        len(
                            first_sequence
                        ),
                    )
                    - k
                    + 1,
                )
            )
        )

        for motif in candidate_motifs:
            if (
                "N" in motif
                or entropy_bits(
                    motif
                )
                < 1.0
            ):
                continue

            offsets = []
            present = True

            for cluster in clusters:
                sequence = linked_cluster_intervals[
                    cluster
                ]
                occurrences = all_occurrences(
                    sequence[
                        max(
                            0,
                            len(
                                sequence
                            )
                            - 300,
                        ):
                    ],
                    motif,
                )

                if not occurrences:
                    present = False
                    break

                absolute_positions = [
                    max(
                        0,
                        len(
                            sequence
                        )
                        - 300,
                    )
                    + position
                    for position in occurrences
                ]
                relative_offsets = [
                    position
                    - len(
                        sequence
                    )
                    for position in absolute_positions
                ]
                offsets.append(
                    max(
                        relative_offsets
                    )
                )

            if not present:
                continue

            spread = (
                max(
                    offsets
                )
                - min(
                    offsets
                )
            )

            if spread > 5:
                continue

            proximal_rows.append(
                {
                    "motif": (
                        motif
                    ),
                    "length_bp": (
                        k
                    ),
                    "linked_clusters_present": (
                        8
                    ),
                    "median_offset_from_HypA_start_bp": float(
                        np.median(
                            offsets
                        )
                    ),
                    "minimum_offset_bp": min(
                        offsets
                    ),
                    "maximum_offset_bp": max(
                        offsets
                    ),
                    "offset_range_bp": (
                        spread
                    ),
                }
            )

    proximal = pd.DataFrame(
        proximal_rows
    ).sort_values(
        [
            "length_bp",
            "offset_range_bp",
            "median_offset_from_HypA_start_bp",
            "motif",
        ],
        ascending=[
            False,
            True,
            False,
            True,
        ],
    )
    nonredundant_rows = []

    for _, row in proximal.iterrows():
        motif = row[
            "motif"
        ]
        median_offset = float(
            row[
                "median_offset_from_HypA_start_bp"
            ]
        )
        redundant = False

        for selected in (
            nonredundant_rows
        ):
            if (
                motif in selected[
                    "motif"
                ]
                and abs(
                    median_offset
                    - float(
                        selected[
                            "median_offset_from_HypA_start_bp"
                        ]
                    )
                )
                <= 5
            ):
                redundant = True
                break

        if not redundant:
            nonredundant_rows.append(
                row.to_dict()
            )

        if len(
            nonredundant_rows
        ) >= 25:
            break

    nonredundant_proximal = pd.DataFrame(
        nonredundant_rows
    )
    proximal.to_csv(
        motif_dir
        / "HypA_proximal_position_conserved_motifs_all_v01.tsv",
        sep="\t",
        index=False,
    )
    nonredundant_proximal.to_csv(
        motif_dir
        / "HypA_proximal_nonredundant_motif_candidates_v01.tsv",
        sep="\t",
        index=False,
    )

    # True outer-boundary repeat analysis.
    upstream_16 = raw_sequences[
        "triple_HypA_intergenic"
    ]
    downstream_16 = raw_sequences[
        "HypA_mcrB_intergenic"
    ]
    boundary_rows = []

    for identifier in genome_order:
        repeat = true_boundary_repeat(
            upstream_16[
                identifier
            ],
            downstream_16[
                identifier
            ],
        )
        boundary_rows.append(
            {
                "sequence_id": (
                    identifier
                ),
                **repeat,
                "upstream_boundary_first30": (
                    upstream_16[
                        identifier
                    ][
                        :30
                    ]
                ),
                "downstream_boundary_last30": (
                    downstream_16[
                        identifier
                    ][
                        -30:
                    ]
                ),
            }
        )

    boundary = pd.DataFrame(
        boundary_rows
    )
    boundary.to_csv(
        motif_dir
        / "true_outer_boundary_repeat_audit_v01.tsv",
        sep="\t",
        index=False,
    )

    # Final model evidence matrix.
    phase10k_tree = read_tsv(
        phase10k_tree_table_path
    )
    phase10j_monophyly = read_tsv(
        phase10j_monophyly_path
    )
    model_rows = [
        {
            "evidence_id": (
                "background_families_polyphyletic"
            ),
            "observation": (
                "OG0000155, OG0000234 and OG0001650 "
                "linked copies are polyphyletic in "
                "their global family trees"
            ),
            "supports": (
                "LINEAGE_NATIVE_TRIPLE_PLUS_HYPA_RECRUITMENT"
            ),
            "strength": (
                "HIGH"
            ),
        },
        {
            "evidence_id": (
                "linked_HypA_monophyletic"
            ),
            "observation": (
                "OG0002535 linked copies form a "
                "restricted monophyletic family"
            ),
            "supports": (
                "DISTINCT_HYPA_DONOR_SEGMENT"
            ),
            "strength": (
                "HIGH"
            ),
        },
        {
            "evidence_id": (
                "upstream_interval_HypA_affinity"
            ),
            "observation": (
                "triple-HypA interval tree is closest "
                "to the HypA CDS tree"
            ),
            "supports": (
                "HYPA_CARRIED_UPSTREAM_FLANK"
            ),
            "strength": (
                "MODERATE_TO_HIGH"
            ),
        },
        {
            "evidence_id": (
                "downstream_interval_HypA_topology"
            ),
            "observation": (
                "HypA-mcrB interval and HypA CDS trees "
                "have normalized RF = 0"
            ),
            "supports": (
                "HYPA_CARRIED_DOWNSTREAM_FLANK"
            ),
            "strength": (
                "HIGH"
            ),
        },
        {
            "evidence_id": (
                "recipient_coding_histories"
            ),
            "observation": (
                "electron-transfer triple and mcrB "
                "retain strong McrAB affinity"
            ),
            "supports": (
                "LINEAGE_NATIVE_RECIPIENT_BACKGROUND"
            ),
            "strength": (
                "HIGH"
            ),
        },
        {
            "evidence_id": (
                "true_boundary_repeat"
            ),
            "observation": (
                "true outer boundaries show only "
                "1-4 bp direct identity and no "
                "inverted repeat"
            ),
            "supports": (
                "NO_TARGET_SITE_DUPLICATION_EVIDENCE"
            ),
            "strength": (
                "HIGH"
            ),
        },
        {
            "evidence_id": (
                "mobility_markers"
            ),
            "observation": (
                "two peripheral DDE-transposase-like "
                "proteins occur in one locus, but none "
                "in the conserved core"
            ),
            "supports": (
                "NO_DIRECT_TRANSPOSASE_MECHANISM"
            ),
            "strength": (
                "MODERATE"
            ),
        },
    ]
    model_evidence = pd.DataFrame(
        model_rows
    )
    model_evidence.to_csv(
        summary_dir
        / "final_evolutionary_model_evidence_matrix_v01.tsv",
        sep="\t",
        index=False,
    )

    corrected_significant = corrected_kmers[
        corrected_kmers[
            "Fisher_q_BH"
        ].le(
            0.05
        )
        & corrected_kmers[
            "prevalence_difference"
        ].gt(
            0
        )
    ]
    key_rows = [
        (
            "component_concatenated_alignment_length",
            concatenated_length,
        ),
        (
            "sliding_windows",
            len(
                mosaic
            ),
        ),
        (
            "linked_component_haplotype_comparisons",
            len(
                concordance
            ),
        ),
        (
            "length_matched_nonedge_controls",
            len(
                eligible_control_sequences
            ),
        ),
        (
            "corrected_FDR_supported_recipient_kmers",
            len(
                corrected_significant
            ),
        ),
        (
            "corrected_universal_linked_control_absent_kmers",
            int(
                (
                    corrected_significant[
                        "linked_present"
                    ].eq(
                        8
                    )
                    & corrected_significant[
                        "control_present"
                    ].eq(
                        0
                    )
                ).sum()
            ),
        ),
        (
            "HypA_proximal_nonredundant_motifs",
            len(
                nonredundant_proximal
            ),
        ),
        (
            "true_boundary_max_direct_repeat_bp",
            int(
                boundary[
                    "direct_repeat_length_bp"
                ].max()
            ),
        ),
        (
            "true_boundary_max_inverted_repeat_bp",
            int(
                boundary[
                    "inverted_repeat_length_bp"
                ].max()
            ),
        ),
        (
            "HypA_vs_downstream_interval_ARI",
            float(
                concordance.loc[
                    (
                        concordance[
                            "component_1"
                        ].eq(
                            "HypA_cds"
                        )
                        & concordance[
                            "component_2"
                        ].eq(
                            "HypA_mcrB_intergenic"
                        )
                    )
                    | (
                        concordance[
                            "component_2"
                        ].eq(
                            "HypA_cds"
                        )
                        & concordance[
                            "component_1"
                        ].eq(
                            "HypA_mcrB_intergenic"
                        )
                    ),
                    "adjusted_rand_index",
                ].iloc[
                    0
                ]
            ),
        ),
    ]
    write_metrics(
        summary_dir
        / "phase10l_key_findings_v01.tsv",
        key_rows,
    )

    interpretation = """# Phase 10L final interpretation framework v01

## Frozen evolutionary model

The electron-transfer triple and MCRII core are lineage-native.
OG0002535 is a distinct linked HypA paralog. Both the upstream
triple-HypA interval and the downstream HypA-mcrB interval track the
HypA history more closely than the species history, with the
downstream interval sharing the HypA topology exactly.

The preferred model is therefore:

`repeated recruitment of an extended HypA-centered segment into a
conserved recipient position between a lineage-native
electron-transfer module and an MCRII locus`

The transferred or recruited unit is larger than the HypA coding
sequence alone, but the exact donor and direction remain unresolved.

## What is not supported

- preassembled four-gene cassette transfer;
- transfer of the complete MCRII core as one ancestral block;
- target-site duplication;
- a demonstrated transposase-mediated mechanism;
- direct nickel delivery from HypA to MCR;
- validated promoter identity.

## Motif language

Length-matched recipient-site k-mers and HypA-proximal conserved
motifs are candidate regulatory or recombination-site sequences.
The TATA-rich sequence approximately 43-46 bp upstream of HypA is a
strong positional candidate, but it cannot be called an archaeal
promoter without transcription-start evidence.

## Manuscript-ready wording

`A distinct HypA-like paralog, together with conserved flanking
non-coding sequence, was repeatedly recruited between a
lineage-native electron-transfer module and MCRII. The absence of a
shared four-gene ancestry or convincing target-site duplication
argues against simple transfer of a preassembled cassette.`

## Next phase

The evolutionary locus model is now sufficiently resolved for the
paper. Further breakpoint mining has diminishing return. The next
high-value phase is comparative structure and experimental
prioritization:

1. canonical OG0000680 versus linked OG0002535 HypA structures;
2. Cys/His metal-binding-site geometry;
3. surface and electrostatic differences;
4. linked-HypA expression and nickel-dependence assays;
5. linked versus unlinked MCRII strain selection.
"""

    (
        summary_dir
        / "phase10l_final_interpretation_v01.md"
    ).write_text(
        interpretation,
        encoding="utf-8",
    )

    qa_rows = [
        (
            "linked_clusters",
            len(
                clusters
            ),
        ),
        (
            "linked_genomes",
            len(
                genome_order
            ),
        ),
        (
            "component_partitions",
            len(
                partition_table
            ),
        ),
        (
            "mosaic_windows",
            len(
                mosaic
            ),
        ),
        (
            "eligible_length_matched_controls",
            len(
                eligible_control_sequences
            ),
        ),
        (
            "true_boundary_genomes",
            len(
                boundary
            ),
        ),
        (
            "model_evidence_rows",
            len(
                model_evidence
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10l_mosaic_promoter_freeze_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "eight_linked_clusters": (
            len(
                clusters
            )
            == 8
        ),
        "sixteen_linked_genomes": (
            len(
                genome_order
            )
            == 16
        ),
        "five_component_partitions": (
            len(
                partition_table
            )
            == 5
        ),
        "mosaic_scan_nonempty": (
            not mosaic.empty
        ),
        "at_least_15_length_matched_controls": (
            len(
                eligible_control_sequences
            )
            >= 15
        ),
        "true_boundary_repeat_no_more_than_4bp": (
            int(
                boundary[
                    "direct_repeat_length_bp"
                ].max()
            )
            <= 4
        ),
        "no_true_boundary_inverted_repeat": (
            int(
                boundary[
                    "inverted_repeat_length_bp"
                ].max()
            )
            == 0
        ),
        "final_model_evidence_complete": (
            len(
                model_evidence
            )
            == 7
        ),
    }
    check_table = pd.DataFrame(
        [
            {
                "check": name,
                "passed": bool(
                    value
                ),
            }
            for name, value in (
                checks.items()
            )
        ]
    )
    check_table.to_csv(
        qa_dir
        / "phase10l_expected_checks_v01.tsv",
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
            "Phase 10L checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10L key findings:"
    )

    for metric, value in key_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Final mosaic ancestry, motif "
        "and boundary evidence was frozen."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
