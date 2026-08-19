#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis


EXPECTED = {
    "linked_genomes": 16,
    "canonical_copies": 16,
    "linked_copies": 16,
    "canonical_haplotypes": 8,
    "linked_haplotypes": 7,
    "structure_queries": 15,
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


def sanitize_identifier(
    value: str,
) -> str:
    return re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        str(
            value
        ),
    ).strip(
        "_"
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


def extract_sequences(
    path: Path,
    wanted: set[str],
) -> dict[str, str]:
    output: dict[str, str] = {}

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for record in SeqIO.parse(
            handle,
            "fasta",
        ):
            if record.id in wanted:
                output[
                    record.id
                ] = str(
                    record.seq
                ).upper().rstrip(
                    "*"
                )

    return output


def sequence_features(
    sequence: str,
) -> dict[str, object]:
    analysis = ProteinAnalysis(
        sequence
    )
    charged = (
        sequence.count(
            "K"
        )
        + sequence.count(
            "R"
        )
        + sequence.count(
            "H"
        )
        - sequence.count(
            "D"
        )
        - sequence.count(
            "E"
        )
    )

    return {
        "length_aa": len(
            sequence
        ),
        "cysteine_count": (
            sequence.count(
                "C"
            )
        ),
        "histidine_count": (
            sequence.count(
                "H"
            )
        ),
        "lysine_count": (
            sequence.count(
                "K"
            )
        ),
        "arginine_count": (
            sequence.count(
                "R"
            )
        ),
        "acidic_residue_count": (
            sequence.count(
                "D"
            )
            + sequence.count(
                "E"
            )
        ),
        "simple_charge_index": (
            charged
        ),
        "predicted_isoelectric_point": float(
            analysis.isoelectric_point()
        ),
        "gravy": float(
            analysis.gravy()
        ),
        "aromaticity": float(
            analysis.aromaticity()
        ),
        "cysteine_positions_1based": ";".join(
            str(
                index
            )
            for index, amino_acid in enumerate(
                sequence,
                start=1,
            )
            if amino_acid == "C"
        ),
        "histidine_positions_1based": ";".join(
            str(
                index
            )
            for index, amino_acid in enumerate(
                sequence,
                start=1,
            )
            if amino_acid == "H"
        ),
        "N_terminal_20aa": (
            sequence[
                :20
            ]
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
    pangenome = (
        analysis
        / "20_rumen_pangenome"
    )
    phase10h = (
        pangenome
        / "10_HypA_paralog_origin"
    )
    output_root = (
        pangenome
        / "15_paired_HypA_structure"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    input_dir = (
        output_root
        / "01_inputs"
    )
    sequence_dir = (
        output_root
        / "02_sequence_analysis"
    )

    for directory in (
        qa_dir,
        input_dir,
        sequence_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    assignment_path = (
        phase10h
        / "01_inputs"
        / "K04651_HypA_398_protein_haplotype_assignments_v01.tsv"
    )
    manifest_path = (
        pangenome
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    trait_path = (
        phase10h
        / "01_inputs"
        / "HypA_MCRII_species_tree_trait_matrix_v01.tsv"
    )
    phase10i_registry_path = (
        pangenome
        / "11_MCRII_locus_transfer"
        / "01_inputs"
        / "MCRII_15_locus_representatives_v01.tsv"
    )

    for path in (
        assignment_path,
        manifest_path,
        trait_path,
        phase10i_registry_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    assignments = read_tsv(
        assignment_path,
        dtype=str,
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    traits = read_tsv(
        trait_path,
        dtype=str,
    )
    phase10i = read_tsv(
        phase10i_registry_path,
        dtype=str,
    )

    linked_genomes = set(
        assignments.loc[
            assignments[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "analysis_id",
        ]
    )

    if len(
        linked_genomes
    ) != EXPECTED[
        "linked_genomes"
    ]:
        raise SystemExit(
            "Expected sixteen linked-HypA genomes"
        )

    paired = assignments[
        assignments[
            "analysis_id"
        ].isin(
            linked_genomes
        )
        & assignments[
            "family_id"
        ].isin(
            [
                "OG0000680",
                "OG0002535",
            ]
        )
    ].copy()
    copy_counts = (
        paired.groupby(
            [
                "analysis_id",
                "family_id",
            ]
        ).size().unstack(
            fill_value=0
        )
    )

    if (
        not copy_counts[
            "OG0000680"
        ].eq(
            1
        ).all()
        or not copy_counts[
            "OG0002535"
        ].eq(
            1
        ).all()
    ):
        raise SystemExit(
            "Each linked genome must contain exactly "
            "one canonical and one linked HypA copy"
        )

    manifest_index = manifest.set_index(
        "analysis_id"
    )
    sequence_map: dict[
        str,
        str,
    ] = {}

    for analysis_id, group in paired.groupby(
        "analysis_id"
    ):
        sequence_map.update(
            extract_sequences(
                Path(
                    manifest_index.loc[
                        analysis_id,
                        "prodigal_faa",
                    ]
                ),
                set(
                    group[
                        "protein_id"
                    ]
                ),
            )
        )

    if len(
        sequence_map
    ) != 32:
        missing = sorted(
            set(
                paired[
                    "protein_id"
                ]
            )
            - set(
                sequence_map
            )
        )
        raise SystemExit(
            "Paired HypA protein sequences missing: "
            + ", ".join(
                missing[
                    :10
                ]
            )
        )

    paired[
        "sequence"
    ] = paired[
        "protein_id"
    ].map(
        sequence_map
    )
    paired[
        "paralog_class"
    ] = paired[
        "family_id"
    ].map(
        {
            "OG0000680": "CANONICAL",
            "OG0002535": "LINKED",
        }
    )
    if "source_collection" not in manifest.columns:
        manifest = manifest.copy()
        manifest[
            "source_collection"
        ] = manifest[
            "analysis_id"
        ].astype(
            str
        ).str.extract(
            r"^([^_]+)",
            expand=False,
        ).fillna(
            "UNKNOWN"
        )

    paired = paired.merge(
        manifest[
            [
                "analysis_id",
                "cluster_id",
                "assigned_species",
                "checkm2_quality_tier",
                "checkm2_completeness",
                "checkm2_contamination",
                "is_genome_representative",
                "is_MCR_context_representative",
                "source_collection",
            ]
        ],
        on=[
            "analysis_id",
            "cluster_id",
            "assigned_species",
        ],
        how="left",
        validate="many_to_one",
        suffixes=(
            "",
            "_manifest",
        ),
    )
    paired = paired.merge(
        traits[
            [
                "cluster_id",
                "has_mcrDG_fusion_bool",
                "is_C452A_cluster",
                "MCR_state_v01",
            ]
        ],
        on="cluster_id",
        how="left",
        validate="many_to_one",
        suffixes=(
            "",
            "_trait",
        ),
    )

    feature_rows = []

    for _, row in paired.iterrows():
        feature_rows.append(
            {
                "protein_id": (
                    row[
                        "protein_id"
                    ]
                ),
                **sequence_features(
                    row[
                        "sequence"
                    ]
                ),
            }
        )

    features = pd.DataFrame(
        feature_rows
    )
    paired = paired.merge(
        features,
        on="protein_id",
        how="left",
        validate="one_to_one",
    )

    # A stable paired ID avoids very long analysis identifiers in alignments.
    genome_ids = {
        analysis_id: (
            f"PAIR{index:02d}"
        )
        for index, analysis_id in enumerate(
            sorted(
                linked_genomes
            ),
            start=1,
        )
    }
    paired[
        "paired_genome_id"
    ] = paired[
        "analysis_id"
    ].map(
        genome_ids
    )
    paired[
        "paired_sequence_id"
    ] = (
        paired[
            "paired_genome_id"
        ]
        + "__"
        + paired[
            "paralog_class"
        ]
    )

    # Unique structural queries use existing exact haplotypes.
    haplotype_rows = []

    for (
        family_id,
        haplotype_id,
    ), group in paired.groupby(
        [
            "family_id",
            "haplotype_id",
        ],
        sort=True,
    ):
        sequences = set(
            group[
                "sequence"
            ]
        )

        if len(
            sequences
        ) != 1:
            raise RuntimeError(
                f"Haplotype {haplotype_id} contains "
                "multiple sequences"
            )

        sequence = next(
            iter(
                sequences
            )
        )
        paralog_class = (
            "CANONICAL"
            if family_id
            == "OG0000680"
            else "LINKED"
        )
        query_id = (
            f"{paralog_class}__"
            f"{sanitize_identifier(haplotype_id)}"
        )

        # Representative prioritization.
        current = group.copy()
        current[
            "quality_score"
        ] = current[
            "checkm2_quality_tier"
        ].map(
            {
                "HQ_ANALYSIS_90_5": 3,
                "MQ_ANALYSIS_70_10": 2,
                "BELOW_MQ": 1,
            }
        ).fillna(
            0
        )
        current[
            "context_score"
        ] = current[
            "is_MCR_context_representative"
        ].map(
            bool_value
        ).astype(
            int
        )
        current[
            "genome_rep_score"
        ] = current[
            "is_genome_representative"
        ].map(
            bool_value
        ).astype(
            int
        )
        current[
            "completeness_numeric"
        ] = pd.to_numeric(
            current[
                "checkm2_completeness"
            ],
            errors="coerce",
        )
        current[
            "contamination_numeric"
        ] = pd.to_numeric(
            current[
                "checkm2_contamination"
            ],
            errors="coerce",
        )
        representative = current.sort_values(
            [
                "quality_score",
                "context_score",
                "genome_rep_score",
                "completeness_numeric",
                "contamination_numeric",
                "analysis_id",
            ],
            ascending=[
                False,
                False,
                False,
                False,
                True,
                True,
            ],
        ).iloc[
            0
        ]
        haplotype_rows.append(
            {
                "structure_query_id": (
                    query_id
                ),
                "family_id": (
                    family_id
                ),
                "paralog_class": (
                    paralog_class
                ),
                "haplotype_id": (
                    haplotype_id
                ),
                "sequence": (
                    sequence
                ),
                "protein_instances": len(
                    group
                ),
                "ANI_clusters": group[
                    "cluster_id"
                ].nunique(),
                "representative_analysis_id": (
                    representative[
                        "analysis_id"
                    ]
                ),
                "representative_cluster_id": (
                    representative[
                        "cluster_id"
                    ]
                ),
                "representative_protein_id": (
                    representative[
                        "protein_id"
                    ]
                ),
                **sequence_features(
                    sequence
                ),
            }
        )

    haplotypes = pd.DataFrame(
        haplotype_rows
    )

    observed_haplotypes = {
        "canonical_haplotypes": int(
            haplotypes[
                "paralog_class"
            ].eq(
                "CANONICAL"
            ).sum()
        ),
        "linked_haplotypes": int(
            haplotypes[
                "paralog_class"
            ].eq(
                "LINKED"
            ).sum()
        ),
        "structure_queries": len(
            haplotypes
        ),
    }

    for metric, expected in (
        (
            "canonical_haplotypes",
            8,
        ),
        (
            "linked_haplotypes",
            7,
        ),
        (
            "structure_queries",
            15,
        ),
    ):
        if observed_haplotypes[
            metric
        ] != expected:
            raise SystemExit(
                f"{metric} changed: expected={expected}; "
                f"observed={observed_haplotypes[metric]}"
            )

    query_map = dict(
        zip(
            haplotypes[
                "haplotype_id"
            ],
            haplotypes[
                "structure_query_id"
            ],
        )
    )
    paired[
        "structure_query_id"
    ] = paired[
        "haplotype_id"
    ].map(
        query_map
    )

    paired.drop(
        columns=[
            "sequence",
        ]
    ).to_csv(
        input_dir
        / "paired_16_genome_HypA_registry_v01.tsv",
        sep="\t",
        index=False,
    )
    haplotypes.drop(
        columns=[
            "sequence",
        ]
    ).to_csv(
        input_dir
        / "paired_HypA_15_structure_query_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    with (
        input_dir
        / "paired_HypA_15_unique_haplotypes_colabfold_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        row[
                            "sequence"
                        ]
                    ),
                    id=row[
                        "structure_query_id"
                    ],
                    description=(
                        f"family={row['family_id']} "
                        f"haplotype={row['haplotype_id']} "
                        f"instances={row['protein_instances']}"
                    ),
                )
                for _, row in haplotypes.iterrows()
            ],
            handle,
            "fasta",
        )

    with (
        sequence_dir
        / "paired_32_same_genome_HypA_sequences_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        row[
                            "sequence"
                        ]
                    ),
                    id=row[
                        "paired_sequence_id"
                    ],
                    description=(
                        f"analysis={row['analysis_id']} "
                        f"cluster={row['cluster_id']} "
                        f"hap={row['haplotype_id']}"
                    ),
                )
                for _, row in paired.sort_values(
                    [
                        "paired_genome_id",
                        "paralog_class",
                    ]
                ).iterrows()
            ],
            handle,
            "fasta",
        )

    with (
        sequence_dir
        / "paired_HypA_15_unique_haplotypes_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        row[
                            "sequence"
                        ]
                    ),
                    id=row[
                        "structure_query_id"
                    ],
                    description=(
                        f"class={row['paralog_class']} "
                        f"hap={row['haplotype_id']}"
                    ),
                )
                for _, row in haplotypes.iterrows()
            ],
            handle,
            "fasta",
        )

    # Select one reference pair for figure generation:
    # the most frequent linked haplotype and its most frequent paired canonical hap.
    linked_frequency = paired[
        paired[
            "paralog_class"
        ].eq(
            "LINKED"
        )
    ][
        "haplotype_id"
    ].value_counts()
    reference_linked_hap = (
        linked_frequency.index[
            0
        ]
    )
    reference_genomes = set(
        paired.loc[
            paired[
                "haplotype_id"
            ].eq(
                reference_linked_hap
            ),
            "analysis_id",
        ]
    )
    paired_canonical_frequency = paired[
        paired[
            "analysis_id"
        ].isin(
            reference_genomes
        )
        & paired[
            "paralog_class"
        ].eq(
            "CANONICAL"
        )
    ][
        "haplotype_id"
    ].value_counts()
    reference_canonical_hap = (
        paired_canonical_frequency.index[
            0
        ]
    )
    reference_pair = pd.DataFrame(
        [
            {
                "reference_role": (
                    "CANONICAL"
                ),
                "haplotype_id": (
                    reference_canonical_hap
                ),
                "structure_query_id": (
                    query_map[
                        reference_canonical_hap
                    ]
                ),
            },
            {
                "reference_role": (
                    "LINKED"
                ),
                "haplotype_id": (
                    reference_linked_hap
                ),
                "structure_query_id": (
                    query_map[
                        reference_linked_hap
                    ]
                ),
            },
        ]
    )
    reference_pair.to_csv(
        input_dir
        / "HypA_structure_figure_reference_pair_v01.tsv",
        sep="\t",
        index=False,
    )

    # Experimental candidate ranking: one candidate per linked haplotype.
    linked_rows = paired[
        paired[
            "paralog_class"
        ].eq(
            "LINKED"
        )
    ].copy()
    linked_rows[
        "quality_score"
    ] = linked_rows[
        "checkm2_quality_tier"
    ].map(
        {
            "HQ_ANALYSIS_90_5": 30,
            "MQ_ANALYSIS_70_10": 20,
            "BELOW_MQ": 0,
        }
    ).fillna(
        0
    )
    linked_rows[
        "completeness_score"
    ] = pd.to_numeric(
        linked_rows[
            "checkm2_completeness"
        ],
        errors="coerce",
    ).fillna(
        0
    ) / 10
    linked_rows[
        "contamination_penalty"
    ] = pd.to_numeric(
        linked_rows[
            "checkm2_contamination"
        ],
        errors="coerce",
    ).fillna(
        100
    )
    linked_rows[
        "reference_source_bonus"
    ] = linked_rows[
        "analysis_id"
    ].str.contains(
        "Hungate1000|JGI_reference",
        regex=True,
    ).astype(
        int
    ) * 15
    linked_rows[
        "genome_rep_bonus"
    ] = linked_rows[
        "is_genome_representative"
    ].map(
        bool_value
    ).astype(
        int
    ) * 5
    linked_rows[
        "context_rep_bonus"
    ] = linked_rows[
        "is_MCR_context_representative"
    ].map(
        bool_value
    ).astype(
        int
    ) * 5
    linked_rows[
        "experimental_priority_score"
    ] = (
        linked_rows[
            "quality_score"
        ]
        + linked_rows[
            "completeness_score"
        ]
        - linked_rows[
            "contamination_penalty"
        ]
        + linked_rows[
            "reference_source_bonus"
        ]
        + linked_rows[
            "genome_rep_bonus"
        ]
        + linked_rows[
            "context_rep_bonus"
        ]
    )
    linked_candidates = (
        linked_rows.sort_values(
            [
                "haplotype_id",
                "experimental_priority_score",
                "analysis_id",
            ],
            ascending=[
                True,
                False,
                True,
            ],
        )
        .groupby(
            "haplotype_id",
            as_index=False,
            sort=True,
        )
        .head(
            1
        )
        .sort_values(
            "experimental_priority_score",
            ascending=False,
        )
        .reset_index(
            drop=True
        )
    )
    linked_candidates[
        "candidate_rank"
    ] = np.arange(
        1,
        len(
            linked_candidates
        )
        + 1,
    )
    linked_candidates[
        [
            "candidate_rank",
            "experimental_priority_score",
            "analysis_id",
            "cluster_id",
            "assigned_species",
            "haplotype_id",
            "protein_id",
            "checkm2_quality_tier",
            "checkm2_completeness",
            "checkm2_contamination",
            "has_mcrDG_fusion_bool",
            "is_C452A_cluster",
            "source_collection",
            "reference_source_bonus",
        ]
    ].to_csv(
        input_dir
        / "linked_HypA_experimental_candidate_ranking_v01.tsv",
        sep="\t",
        index=False,
    )

    # Strict-complete unlinked MCRII controls from Phase 10I.
    unlinked_controls = phase10i[
        ~phase10i[
            "linked_HypA_present"
        ].map(
            bool_value
        )
    ].copy()
    unlinked_controls[
        "control_priority_score"
    ] = (
        unlinked_controls[
            "checkm2_quality_tier"
        ].map(
            {
                "HQ_ANALYSIS_90_5": 30,
                "MQ_ANALYSIS_70_10": 20,
                "BELOW_MQ": 0,
            }
        ).fillna(
            0
        )
        + pd.to_numeric(
            unlinked_controls[
                "checkm2_completeness"
            ],
            errors="coerce",
        ).fillna(
            0
        )
        / 10
        - pd.to_numeric(
            unlinked_controls[
                "checkm2_contamination"
            ],
            errors="coerce",
        ).fillna(
            100
        )
    )
    unlinked_controls.sort_values(
        "control_priority_score",
        ascending=False,
    ).to_csv(
        input_dir
        / "unlinked_MCRII_experimental_controls_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        (
            "linked_genomes",
            len(
                linked_genomes
            ),
        ),
        (
            "paired_protein_sequences",
            len(
                paired
            ),
        ),
        (
            "canonical_haplotypes_in_linked_genomes",
            observed_haplotypes[
                "canonical_haplotypes"
            ],
        ),
        (
            "linked_haplotypes",
            observed_haplotypes[
                "linked_haplotypes"
            ],
        ),
        (
            "structure_queries",
            observed_haplotypes[
                "structure_queries"
            ],
        ),
        (
            "linked_experimental_candidates",
            len(
                linked_candidates
            ),
        ),
        (
            "unlinked_strict_MCRII_controls",
            len(
                unlinked_controls
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10m_input_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "sixteen_one_to_one_paralog_pairs": (
            len(
                copy_counts
            )
            == 16
            and copy_counts[
                "OG0000680"
            ].eq(
                1
            ).all()
            and copy_counts[
                "OG0002535"
            ].eq(
                1
            ).all()
        ),
        "all_32_sequences_recovered": (
            len(
                sequence_map
            )
            == 32
        ),
        "fifteen_structure_queries": (
            len(
                haplotypes
            )
            == 15
        ),
        "eight_canonical_haplotypes": (
            observed_haplotypes[
                "canonical_haplotypes"
            ]
            == 8
        ),
        "seven_linked_haplotypes": (
            observed_haplotypes[
                "linked_haplotypes"
            ]
            == 7
        ),
        "one_candidate_per_linked_haplotype": (
            len(
                linked_candidates
            )
            == 7
        ),
        "seven_unlinked_complete_controls": (
            len(
                unlinked_controls
            )
            == 7
        ),
    }
    checks_table = pd.DataFrame(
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
    checks_table.to_csv(
        qa_dir
        / "phase10m_input_expected_checks_v01.tsv",
        sep="\t",
        index=False,
    )

    if not checks_table[
        "passed"
    ].all():
        failed = checks_table.loc[
            ~checks_table[
                "passed"
            ],
            "check",
        ].tolist()
        raise SystemExit(
            "Phase 10M input checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10M input QA:"
    )

    for metric, value in (
        qa_rows
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Paired canonical-linked HypA "
        "structure inputs were prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
