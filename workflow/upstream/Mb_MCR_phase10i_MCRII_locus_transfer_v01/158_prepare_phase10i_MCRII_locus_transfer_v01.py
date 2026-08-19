#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


EXPECTED = {
    "MCRII_clusters": 17,
    "linked_clusters": 8,
    "unlinked_clusters": 9,
    "strict_MCRII_loci": 25,
}


QUALITY_SCORE = {
    "HQ_ANALYSIS_90_5": 3,
    "MQ_ANALYSIS_70_10": 2,
    "BELOW_MQ": 1,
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


def extract_proteins(
    fasta: Path,
    wanted: set[str],
) -> dict[str, str]:
    output: dict[str, str] = {}

    with fasta.open(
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


def select_representatives(
    mcrii_loci: pd.DataFrame,
    manifest: pd.DataFrame,
    linked_pair_registry: pd.DataFrame,
) -> pd.DataFrame:
    manifest_columns = [
        "analysis_id",
        "checkm2_quality_tier",
        "checkm2_completeness",
        "checkm2_contamination",
        "is_genome_representative",
        "is_MCR_context_representative",
        "prodigal_faa",
    ]
    table = mcrii_loci.merge(
        manifest[
            manifest_columns
        ],
        on="analysis_id",
        how="left",
        validate="many_to_one",
    )

    if table[
        "prodigal_faa"
    ].eq(
        ""
    ).any():
        raise RuntimeError(
            "Some MCRII loci lack proteome paths"
        )

    linked_locus_map = dict(
        zip(
            linked_pair_registry[
                "cluster_id"
            ],
            linked_pair_registry[
                "MCR_locus_id"
            ],
        )
    )
    rows = []

    for cluster_id, group in table.groupby(
        "cluster_id",
        sort=True,
    ):
        forced_locus = linked_locus_map.get(
            cluster_id
        )

        if forced_locus:
            selected = group[
                group[
                    "locus_id"
                ].eq(
                    forced_locus
                )
            ]

            if len(
                selected
            ) != 1:
                raise RuntimeError(
                    f"Linked locus {forced_locus} was not "
                    f"uniquely found for {cluster_id}"
                )

            rows.append(
                selected.iloc[
                    0
                ]
            )
            continue

        group = group.copy()
        group[
            "context_score"
        ] = group[
            "is_MCR_context_representative"
        ].map(
            bool_value
        ).astype(
            int
        )
        group[
            "quality_score"
        ] = group[
            "checkm2_quality_tier"
        ].map(
            QUALITY_SCORE
        ).fillna(
            0
        )
        group[
            "genome_rep_score"
        ] = group[
            "is_genome_representative"
        ].map(
            bool_value
        ).astype(
            int
        )
        group[
            "completeness_numeric"
        ] = pd.to_numeric(
            group[
                "checkm2_completeness"
            ],
            errors="coerce",
        )
        group[
            "contamination_numeric"
        ] = pd.to_numeric(
            group[
                "checkm2_contamination"
            ],
            errors="coerce",
        )

        group = group.sort_values(
            [
                "context_score",
                "quality_score",
                "genome_rep_score",
                "completeness_numeric",
                "contamination_numeric",
                "analysis_id",
                "locus_id",
            ],
            ascending=[
                False,
                False,
                False,
                False,
                True,
                True,
                True,
            ],
        )
        rows.append(
            group.iloc[
                0
            ]
        )

    return pd.DataFrame(
        rows
    ).sort_values(
        "cluster_id"
    ).reset_index(
        drop=True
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
    pangenome = (
        analysis
        / "20_rumen_pangenome"
    )
    output_root = (
        pangenome
        / "11_MCRII_locus_transfer"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    input_dir = (
        output_root
        / "01_inputs"
    )
    neighborhood_dir = (
        output_root
        / "02_neighborhoods"
    )
    phylo_dir = (
        output_root
        / "03_phylogeny"
    )

    for directory in (
        qa_dir,
        input_dir,
        neighborhood_dir,
        phylo_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    mcrabg_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrABG222_with_cluster_species_v01.tsv"
    )
    manifest_path = (
        pangenome
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    trait_path = (
        pangenome
        / "10_HypA_paralog_origin"
        / "01_inputs"
        / "HypA_MCRII_species_tree_trait_matrix_v01.tsv"
    )
    linked_pairs_path = (
        pangenome
        / "09_HypA_MCRII_module"
        / "01_inputs"
        / "HypA_McrA_cluster_pair_registry_v01.tsv"
    )
    hypa_cluster_fasta = (
        pangenome
        / "09_HypA_MCRII_module"
        / "01_inputs"
        / "OG0002535_cluster_representatives_v01.faa"
    )
    neighborhoods_path = (
        pangenome
        / "07_MCR_candidate_neighborhoods"
        / "02_MCR_neighborhoods"
        / "MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz"
    )
    target_locus_path = (
        pangenome
        / "07_MCR_candidate_neighborhoods"
        / "02_MCR_neighborhoods"
        / "target_MCR_locus_registry_v01.tsv"
    )
    species_tree_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    )
    linked_hypa_tree_path = (
        pangenome
        / "10_HypA_paralog_origin"
        / "03_HypA_paralog_phylogeny"
        / "K04651_HypA_all_haplotype_tree_v01.treefile"
    )
    hypa_haplotype_registry_path = (
        pangenome
        / "10_HypA_paralog_origin"
        / "01_inputs"
        / "K04651_HypA_haplotype_registry_v01.tsv"
    )

    required = [
        mcrabg_path,
        manifest_path,
        trait_path,
        linked_pairs_path,
        hypa_cluster_fasta,
        neighborhoods_path,
        target_locus_path,
        species_tree_path,
        linked_hypa_tree_path,
        hypa_haplotype_registry_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    mcrabg = read_tsv(
        mcrabg_path,
        dtype=str,
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    trait = read_tsv(
        trait_path,
        dtype=str,
    )
    linked_pairs = read_tsv(
        linked_pairs_path,
        dtype=str,
    )
    neighborhoods = read_tsv(
        neighborhoods_path
    )
    target_loci = read_tsv(
        target_locus_path,
        dtype=str,
    )
    hypa_haplotypes = read_tsv(
        hypa_haplotype_registry_path,
        dtype=str,
    )

    mcrii_loci = mcrabg[
        mcrabg[
            "is_MCRII_like"
        ].map(
            bool_value
        )
    ].copy()

    if len(
        mcrii_loci
    ) != EXPECTED[
        "strict_MCRII_loci"
    ]:
        raise SystemExit(
            f"Expected 25 strict MCRII loci; "
            f"observed={len(mcrii_loci)}"
        )

    linked_clusters = set(
        trait.loc[
            trait[
                "OG0002535_linked_HypA_present"
            ].map(
                bool_value
            ),
            "cluster_id",
        ]
    )
    mcrii_clusters = set(
        trait.loc[
            trait[
                "MCRII_present"
            ].map(
                bool_value
            ),
            "cluster_id",
        ]
    )
    unlinked_clusters = (
        mcrii_clusters
        - linked_clusters
    )

    if len(
        mcrii_clusters
    ) != EXPECTED[
        "MCRII_clusters"
    ]:
        raise SystemExit(
            "Expected 17 MCRII-positive clusters"
        )

    if len(
        linked_clusters
    ) != EXPECTED[
        "linked_clusters"
    ]:
        raise SystemExit(
            "Expected 8 linked-HypA clusters"
        )

    if len(
        unlinked_clusters
    ) != EXPECTED[
        "unlinked_clusters"
    ]:
        raise SystemExit(
            "Expected 9 unlinked MCRII clusters"
        )

    if set(
        mcrii_loci[
            "cluster_id"
        ]
    ) != mcrii_clusters:
        raise SystemExit(
            "Strict MCRII loci do not cover the same "
            "17 clusters as the trait matrix"
        )

    representatives = select_representatives(
        mcrii_loci,
        manifest,
        linked_pairs,
    )

    if len(
        representatives
    ) != 17:
        raise SystemExit(
            "Failed to select 17 MCRII locus "
            "representatives"
        )

    representatives[
        "linked_HypA_present"
    ] = representatives[
        "cluster_id"
    ].isin(
        linked_clusters
    )
    representatives = representatives.merge(
        trait[
            [
                "cluster_id",
                "species_tree_tip",
                "GTDB_species",
                "MCR_state_v01",
                "has_mcrDG_fusion_bool",
                "is_C452A_cluster",
            ]
        ],
        on="cluster_id",
        how="left",
        validate="one_to_one",
        suffixes=(
            "",
            "_trait",
        ),
    )

    if representatives[
        "species_tree_tip"
    ].eq(
        ""
    ).any():
        raise SystemExit(
            "Some selected loci lack species-tree tips"
        )

    sequence_rows = []
    mcrA_sequences: dict[str, str] = {}
    mcrB_sequences: dict[str, str] = {}

    for analysis_id, group in representatives.groupby(
        "analysis_id"
    ):
        faa = Path(
            group[
                "prodigal_faa"
            ].iloc[
                0
            ]
        )
        wanted_A = set(
            group[
                "mcrA_protein_id"
            ]
        )
        wanted_B = set(
            group[
                "mcrB_protein_id"
            ]
        )
        recovered = extract_proteins(
            faa,
            wanted_A
            | wanted_B,
        )

        for _, row in group.iterrows():
            mcrA_id = row[
                "mcrA_protein_id"
            ]
            mcrB_id = row[
                "mcrB_protein_id"
            ]

            if (
                mcrA_id not in recovered
                or mcrB_id not in recovered
            ):
                raise RuntimeError(
                    f"McrA or McrB sequence missing for "
                    f"{row['cluster_id']}"
                )

            mcrA_sequences[
                row[
                    "cluster_id"
                ]
            ] = recovered[
                mcrA_id
            ]
            mcrB_sequences[
                row[
                    "cluster_id"
                ]
            ] = recovered[
                mcrB_id
            ]
            sequence_rows.append(
                {
                    "cluster_id": (
                        row[
                            "cluster_id"
                        ]
                    ),
                    "analysis_id": (
                        analysis_id
                    ),
                    "locus_id": (
                        row[
                            "locus_id"
                        ]
                    ),
                    "mcrA_protein_id": (
                        mcrA_id
                    ),
                    "mcrB_protein_id": (
                        mcrB_id
                    ),
                    "mcrA_length_aa": len(
                        recovered[
                            mcrA_id
                        ]
                    ),
                    "mcrB_length_aa": len(
                        recovered[
                            mcrB_id
                        ]
                    ),
                }
            )

    sequence_registry = pd.DataFrame(
        sequence_rows
    )
    representatives = representatives.merge(
        sequence_registry,
        on=[
            "cluster_id",
            "analysis_id",
            "locus_id",
            "mcrA_protein_id",
            "mcrB_protein_id",
        ],
        how="left",
        validate="one_to_one",
    )

    representatives.to_csv(
        input_dir
        / "MCRII_17_locus_representatives_v01.tsv",
        sep="\t",
        index=False,
    )

    with (
        phylo_dir
        / "MCRII_17_McrA_representatives_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        mcrA_sequences[
                            row[
                                "cluster_id"
                            ]
                        ]
                    ),
                    id=row[
                        "cluster_id"
                    ],
                    description=(
                        f"linked_HypA="
                        f"{row['linked_HypA_present']} "
                        f"species={row['GTDB_species'] or 'Unclassified'}"
                    ),
                )
                for _, row in representatives.iterrows()
            ],
            handle,
            "fasta",
        )

    with (
        phylo_dir
        / "MCRII_17_McrB_representatives_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        mcrB_sequences[
                            row[
                                "cluster_id"
                            ]
                        ]
                    ),
                    id=row[
                        "cluster_id"
                    ],
                    description=(
                        f"linked_HypA="
                        f"{row['linked_HypA_present']} "
                        f"species={row['GTDB_species'] or 'Unclassified'}"
                    ),
                )
                for _, row in representatives.iterrows()
            ],
            handle,
            "fasta",
        )

    # Copy the eight linked-HypA cluster representatives.
    (
        phylo_dir
        / "OG0002535_8_cluster_representatives_v01.faa"
    ).write_bytes(
        hypa_cluster_fasta.read_bytes()
    )
    (
        input_dir
        / "Methanobrevibacter146_species_tree_v01.treefile"
    ).write_bytes(
        species_tree_path.read_bytes()
    )
    (
        input_dir
        / "K04651_HypA_all_haplotype_tree_v01.treefile"
    ).write_bytes(
        linked_hypa_tree_path.read_bytes()
    )
    hypa_haplotypes.to_csv(
        input_dir
        / "K04651_HypA_haplotype_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    selected_locus_ids = set(
        representatives[
            "locus_id"
        ]
    )
    selected_neighborhoods = neighborhoods[
        neighborhoods[
            "MCR_locus_id"
        ].isin(
            selected_locus_ids
        )
    ].copy()

    if selected_neighborhoods[
        "MCR_locus_id"
    ].nunique() != 17:
        missing = sorted(
            selected_locus_ids
            - set(
                selected_neighborhoods[
                    "MCR_locus_id"
                ]
            )
        )
        raise SystemExit(
            "Neighborhood rows missing for selected loci: "
            + ", ".join(
                missing
            )
        )

    selected_neighborhoods = selected_neighborhoods.merge(
        representatives[
            [
                "locus_id",
                "cluster_id",
                "linked_HypA_present",
                "species_tree_tip",
                "GTDB_species",
            ]
        ].rename(
            columns={
                "locus_id": (
                    "MCR_locus_id"
                ),
                "cluster_id": (
                    "selected_cluster_id"
                ),
            }
        ),
        on="MCR_locus_id",
        how="left",
        validate="many_to_one",
    )

    selected_neighborhoods.to_csv(
        neighborhood_dir
        / "MCRII_17_selected_locus_neighborhoods_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    # Freeze presence matrices at three physical windows.
    presence_rows = []

    for window_bp in (
        5000,
        10000,
        20000,
    ):
        current = selected_neighborhoods[
            pd.to_numeric(
                selected_neighborhoods[
                    "distance_to_MCR_locus_bp"
                ],
                errors="coerce",
            ).le(
                window_bp
            )
            & selected_neighborhoods[
                "family_id"
            ].fillna(
                ""
            ).ne(
                ""
            )
        ].copy()
        current = current.drop_duplicates(
            subset=[
                "MCR_locus_id",
                "family_id",
            ]
        )

        for _, row in current.iterrows():
            presence_rows.append(
                {
                    "window_bp": (
                        window_bp
                    ),
                    "MCR_locus_id": (
                        row[
                            "MCR_locus_id"
                        ]
                    ),
                    "cluster_id": (
                        row[
                            "selected_cluster_id"
                        ]
                    ),
                    "linked_HypA_present": (
                        row[
                            "linked_HypA_present"
                        ]
                    ),
                    "family_id": (
                        row[
                            "family_id"
                        ]
                    ),
                    "is_MCR_gene": (
                        row[
                            "is_MCR_gene"
                        ]
                    ),
                    "MCR_gene_name": (
                        row[
                            "MCR_gene_name"
                        ]
                    ),
                }
            )

    family_presence = pd.DataFrame(
        presence_rows
    )
    family_presence.to_csv(
        neighborhood_dir
        / "MCRII_17_family_presence_by_window_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    # Build normalized ordered signatures around mcrB.
    normalized_rows = []

    for locus_id, group in selected_neighborhoods.groupby(
        "MCR_locus_id",
        sort=True,
    ):
        mcrB = group[
            group[
                "MCR_gene_name"
            ].eq(
                "mcrB"
            )
        ]

        if len(
            mcrB
        ) != 1:
            raise RuntimeError(
                f"Expected one mcrB in {locus_id}; "
                f"observed={len(mcrB)}"
            )

        anchor = mcrB.iloc[
            0
        ]
        orientation = (
            1
            if anchor[
                "gene_strand"
            ]
            == "+"
            else -1
        )
        anchor_mid = (
            float(
                anchor[
                    "gene_start"
                ]
            )
            + float(
                anchor[
                    "gene_end"
                ]
            )
        ) / 2.0

        for _, row in group.iterrows():
            midpoint = (
                float(
                    row[
                        "gene_start"
                    ]
                )
                + float(
                    row[
                        "gene_end"
                    ]
                )
            ) / 2.0
            label = (
                row[
                    "MCR_gene_name"
                ]
                if bool_value(
                    row[
                        "is_MCR_gene"
                    ]
                )
                else (
                    "HypA"
                    if row[
                        "family_id"
                    ]
                    == "OG0002535"
                    else (
                        row[
                            "family_id"
                        ]
                        if str(
                            row[
                                "family_id"
                            ]
                        ).strip()
                        else "NO_FAMILY"
                    )
                )
            )
            normalized_rows.append(
                {
                    **row.to_dict(),
                    "normalized_midpoint_from_mcrB_bp": (
                        (
                            midpoint
                            - anchor_mid
                        )
                        * orientation
                    ),
                    "normalized_gene_strand": (
                        row[
                            "gene_strand"
                        ]
                        if orientation
                        == 1
                        else (
                            "+"
                            if row[
                                "gene_strand"
                            ]
                            == "-"
                            else "-"
                        )
                    ),
                    "display_label": (
                        label
                    ),
                }
            )

    normalized = pd.DataFrame(
        normalized_rows
    ).sort_values(
        [
            "MCR_locus_id",
            "normalized_midpoint_from_mcrB_bp",
        ]
    )
    normalized.to_csv(
        neighborhood_dir
        / "MCRII_17_normalized_neighborhood_order_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    signature_rows = []

    for locus_id, group in normalized.groupby(
        "MCR_locus_id",
        sort=True,
    ):
        first = group.iloc[
            0
        ]
        signature_rows.append(
            {
                "MCR_locus_id": (
                    locus_id
                ),
                "cluster_id": (
                    first[
                        "selected_cluster_id"
                    ]
                ),
                "linked_HypA_present": (
                    first[
                        "linked_HypA_present"
                    ]
                ),
                "GTDB_species": (
                    first[
                        "GTDB_species"
                    ]
                ),
                "MCR_locus_type": (
                    first[
                        "MCR_locus_type"
                    ]
                ),
                "ordered_20kb_signature": (
                    "|".join(
                        group[
                            "display_label"
                        ].astype(
                            str
                        )
                    )
                ),
                "gene_count": len(
                    group
                ),
            }
        )

    pd.DataFrame(
        signature_rows
    ).to_csv(
        neighborhood_dir
        / "MCRII_17_ordered_neighborhood_signatures_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        (
            "strict_MCRII_loci",
            len(
                mcrii_loci
            ),
        ),
        (
            "MCRII_clusters",
            len(
                mcrii_clusters
            ),
        ),
        (
            "linked_clusters",
            len(
                linked_clusters
            ),
        ),
        (
            "unlinked_clusters",
            len(
                unlinked_clusters
            ),
        ),
        (
            "selected_locus_representatives",
            len(
                representatives
            ),
        ),
        (
            "selected_linked_loci",
            int(
                representatives[
                    "linked_HypA_present"
                ].sum()
            ),
        ),
        (
            "McrA_sequences",
            len(
                mcrA_sequences
            ),
        ),
        (
            "McrB_sequences",
            len(
                mcrB_sequences
            ),
        ),
        (
            "selected_neighborhood_loci",
            selected_neighborhoods[
                "MCR_locus_id"
            ].nunique(),
        ),
        (
            "family_presence_windows",
            family_presence[
                "window_bp"
            ].nunique(),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10i_input_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "one_locus_per_17_clusters": (
            len(
                representatives
            )
            == 17
            and representatives[
                "cluster_id"
            ].nunique()
            == 17
        ),
        "linked_loci_for_all_8_clusters": (
            int(
                representatives[
                    "linked_HypA_present"
                ].sum()
            )
            == 8
        ),
        "all_McrA_sequences_recovered": (
            len(
                mcrA_sequences
            )
            == 17
        ),
        "all_McrB_sequences_recovered": (
            len(
                mcrB_sequences
            )
            == 17
        ),
        "all_selected_neighborhoods_recovered": (
            selected_neighborhoods[
                "MCR_locus_id"
            ].nunique()
            == 17
        ),
        "three_window_presence_tables": (
            family_presence[
                "window_bp"
            ].nunique()
            == 3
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
        / "phase10i_input_expected_checks_v01.tsv",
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
            "Phase 10I input checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10I input QA:"
    )

    for metric, value in qa_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Seventeen MCRII locus "
        "representatives and neighborhood matrices "
        "were prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
