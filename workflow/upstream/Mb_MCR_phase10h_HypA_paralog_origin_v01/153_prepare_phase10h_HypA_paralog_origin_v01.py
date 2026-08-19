#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


EXPECTED = {
    "K04651_proteins": 398,
    "K04651_families": 2,
    "canonical_proteins": 382,
    "linked_proteins": 16,
    "linked_genomes": 16,
    "linked_clusters": 8,
    "linked_genomes_with_canonical_copy": 16,
    "selected_loci": 8,
    "clusters": 146,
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


def extract_records(
    fasta_path: Path,
    wanted: set[str],
) -> dict[str, str]:
    output: dict[str, str] = {}

    with fasta_path.open(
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


def load_contigs(
    fasta_path: Path,
    wanted: set[str],
) -> dict[str, str]:
    output: dict[str, str] = {}

    with fasta_path.open(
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
                ).upper()

    return output


def reverse_complement(
    sequence: str,
) -> str:
    return str(
        Seq(
            sequence
        ).reverse_complement()
    )


def oriented_feature_upstream(
    contig: str,
    start: int,
    end: int,
    strand: str,
    upstream_bp: int,
) -> tuple[str, int, int]:
    if strand == "+":
        left = max(
            1,
            start
            - upstream_bp,
        )
        right = (
            start
            - 1
        )
        sequence = contig[
            left - 1:
            right
        ]
    elif strand == "-":
        left = (
            end
            + 1
        )
        right = min(
            len(
                contig
            ),
            end
            + upstream_bp,
        )
        sequence = reverse_complement(
            contig[
                left - 1:
                right
            ]
        )
    else:
        raise ValueError(
            f"Unsupported strand: {strand}"
        )

    return (
        sequence,
        left,
        right,
    )


def assign_haplotypes(
    table: pd.DataFrame,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
]:
    sequence_keys = (
        table[
            [
                "family_id",
                "sequence",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            [
                "family_id",
                "sequence",
            ]
        )
        .reset_index(
            drop=True
        )
    )
    counter = defaultdict(
        int
    )
    key_to_haplotype = {}

    for _, row in sequence_keys.iterrows():
        family = row[
            "family_id"
        ]
        counter[
            family
        ] += 1
        prefix = (
            "HYPA_CANON"
            if family
            == "OG0000680"
            else "HYPA_LINKED"
        )
        key_to_haplotype[
            (
                family,
                row[
                    "sequence"
                ],
            )
        ] = (
            f"{prefix}_HAP"
            f"{counter[family]:04d}"
        )

    table = table.copy()
    table[
        "haplotype_id"
    ] = [
        key_to_haplotype[
            (
                family,
                sequence,
            )
        ]
        for family, sequence in zip(
            table[
                "family_id"
            ],
            table[
                "sequence"
            ],
        )
    ]

    rows = []

    for haplotype_id, group in table.groupby(
        "haplotype_id",
        sort=True,
    ):
        sequence = group[
            "sequence"
        ].iloc[
            0
        ]
        rows.append(
            {
                "haplotype_id": (
                    haplotype_id
                ),
                "family_id": group[
                    "family_id"
                ].iloc[
                    0
                ],
                "sequence_length_aa": len(
                    sequence
                ),
                "protein_instances": len(
                    group
                ),
                "genomes": group[
                    "analysis_id"
                ].nunique(),
                "ANI_clusters": group[
                    "cluster_id"
                ].nunique(),
                "species": group[
                    "assigned_species"
                ].replace(
                    "",
                    "Unclassified",
                ).nunique(),
                "sequence_sha256": (
                    hashlib.sha256(
                        sequence.encode(
                            "utf-8"
                        )
                    ).hexdigest()
                ),
                "sequence": sequence,
            }
        )

    return (
        table,
        pd.DataFrame(
            rows
        ),
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--promoter-window-bp",
        type=int,
        default=300,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    pangenome = (
        analysis
        / "20_rumen_pangenome"
    )
    phase10g = (
        pangenome
        / "09_HypA_MCRII_module"
    )
    output_root = (
        pangenome
        / "10_HypA_paralog_origin"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    input_dir = (
        output_root
        / "01_inputs"
    )
    regulatory_dir = (
        output_root
        / "02_regulatory_sequences"
    )
    phylo_dir = (
        output_root
        / "03_HypA_paralog_phylogeny"
    )

    for directory in (
        qa_dir,
        input_dir,
        regulatory_dir,
        phylo_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    hits_path = (
        phase10g
        / "02_targeted_hydrogenase_scan"
        / "01_parsed"
        / "targeted_KOfam_threshold_protein_hits_v01.tsv.gz"
    )
    family_diversity_path = (
        phase10g
        / "02_targeted_hydrogenase_scan"
        / "01_parsed"
        / "K04651_HypA_family_diversity_v01.tsv"
    )
    cluster_presence_path = (
        phase10g
        / "02_targeted_hydrogenase_scan"
        / "01_parsed"
        / "targeted_KOfam_cluster_presence_matrix_v01.tsv"
    )
    module_burden_path = (
        phase10g
        / "02_targeted_hydrogenase_scan"
        / "01_parsed"
        / "targeted_module_burden_by_cluster_v01.tsv"
    )
    ko_association_path = (
        phase10g
        / "02_targeted_hydrogenase_scan"
        / "01_parsed"
        / "targeted_KO_MCRII_vs_MCRI_associations_v01.tsv"
    )
    pair_registry_path = (
        phase10g
        / "01_inputs"
        / "HypA_McrA_cluster_pair_registry_v01.tsv"
    )
    synteny_path = (
        phase10g
        / "03_neighborhood_annotation"
        / "01_parsed"
        / "MCRII_HypA_8_normalized_synteny_annotation_v01.tsv"
    )
    hypa_distance_path = (
        phase10g
        / "04_phylogeny"
        / "OG0002535_cluster_p_distance_matrix_v01.tsv"
    )
    mcra_distance_path = (
        phase10g
        / "04_phylogeny"
        / "MCRII_McrA_cluster_p_distance_matrix_v01.tsv"
    )
    species_distance_path = (
        phase10g
        / "04_phylogeny"
        / "species_tree_8cluster_patristic_distance_matrix_v01.tsv"
    )
    manifest_path = (
        pangenome
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    cluster_covariates_path = (
        pangenome
        / "06_MCR_state_family_association"
        / "01_design"
        / "cluster_trait_phylogenetic_covariates_v01.tsv"
    )
    tree_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    )

    required = [
        hits_path,
        family_diversity_path,
        cluster_presence_path,
        module_burden_path,
        ko_association_path,
        pair_registry_path,
        synteny_path,
        hypa_distance_path,
        mcra_distance_path,
        species_distance_path,
        manifest_path,
        cluster_covariates_path,
        tree_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required Phase 10G input missing: "
                f"{path}"
            )

    hits = read_tsv(
        hits_path
    )
    hypa_hits = hits[
        hits[
            "KO"
        ].eq(
            "K04651"
        )
    ].copy()
    family_diversity = read_tsv(
        family_diversity_path
    )
    cluster_presence = read_tsv(
        cluster_presence_path
    )
    module_burden = read_tsv(
        module_burden_path
    )
    ko_association = read_tsv(
        ko_association_path
    )
    pair_registry = read_tsv(
        pair_registry_path,
        dtype=str,
    )
    synteny = read_tsv(
        synteny_path
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    cluster_covariates = read_tsv(
        cluster_covariates_path,
        dtype=str,
    )

    observed = {
        "K04651_proteins": len(
            hypa_hits
        ),
        "K04651_families": hypa_hits[
            "family_id"
        ].nunique(),
        "canonical_proteins": int(
            hypa_hits[
                "family_id"
            ].eq(
                "OG0000680"
            ).sum()
        ),
        "linked_proteins": int(
            hypa_hits[
                "family_id"
            ].eq(
                "OG0002535"
            ).sum()
        ),
        "linked_genomes": hypa_hits.loc[
            hypa_hits[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "analysis_id",
        ].nunique(),
        "linked_clusters": hypa_hits.loc[
            hypa_hits[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "cluster_id",
        ].nunique(),
        "selected_loci": synteny[
            "MCR_locus_id"
        ].nunique(),
        "clusters": len(
            cluster_covariates
        ),
    }

    genome_family = (
        hypa_hits.assign(
            present=1
        )
        .pivot_table(
            index="analysis_id",
            columns="family_id",
            values="present",
            aggfunc="max",
            fill_value=0,
        )
    )
    linked_genome_ids = set(
        hypa_hits.loc[
            hypa_hits[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "analysis_id",
        ]
    )
    observed[
        "linked_genomes_with_canonical_copy"
    ] = int(
        genome_family.reindex(
            linked_genome_ids
        )[
            "OG0000680"
        ].gt(
            0
        ).sum()
    )

    for metric, expected in (
        EXPECTED.items()
    ):
        if observed[
            metric
        ] != expected:
            raise SystemExit(
                f"Frozen Phase 10G value changed for "
                f"{metric}: expected={expected}; "
                f"observed={observed[metric]}"
            )

    manifest_index = manifest.set_index(
        "analysis_id"
    )
    protein_ids_by_genome = (
        hypa_hits.groupby(
            "analysis_id"
        )[
            "protein_id"
        ].apply(
            lambda values: set(
                values
            )
        ).to_dict()
    )
    sequence_map: dict[
        str,
        str,
    ] = {}

    for analysis_id, wanted in (
        protein_ids_by_genome.items()
    ):
        faa = Path(
            manifest_index.loc[
                analysis_id,
                "prodigal_faa",
            ]
        )
        sequence_map.update(
            extract_records(
                faa,
                wanted,
            )
        )

    if len(
        sequence_map
    ) != len(
        hypa_hits
    ):
        missing = sorted(
            set(
                hypa_hits[
                    "protein_id"
                ]
            )
            - set(
                sequence_map
            )
        )
        raise SystemExit(
            "K04651 sequences missing: "
            + ", ".join(
                missing[
                    :10
                ]
            )
        )

    sequence_table = hypa_hits[
        [
            "protein_id",
            "analysis_id",
            "family_id",
            "cluster_id",
            "assigned_species",
            "MCR_state_v01",
            "checkm2_quality_tier",
            "checkm2_completeness",
        ]
    ].copy()
    sequence_table[
        "sequence"
    ] = sequence_table[
        "protein_id"
    ].map(
        sequence_map
    )
    (
        sequence_table,
        haplotypes,
    ) = assign_haplotypes(
        sequence_table
    )

    sequence_table.drop(
        columns=[
            "sequence",
        ]
    ).to_csv(
        input_dir
        / "K04651_HypA_398_protein_haplotype_assignments_v01.tsv",
        sep="\t",
        index=False,
    )
    haplotypes.drop(
        columns=[
            "sequence",
        ]
    ).to_csv(
        input_dir
        / "K04651_HypA_haplotype_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    with (
        phylo_dir
        / "K04651_HypA_all_haplotype_sequences_v01.faa"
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
                        "haplotype_id"
                    ],
                    description=(
                        f"family={row['family_id']} "
                        f"instances={row['protein_instances']} "
                        f"clusters={row['ANI_clusters']}"
                    ),
                )
                for _, row
                in haplotypes.iterrows()
            ],
            handle,
            "fasta",
        )

    for family_id, filename in (
        (
            "OG0000680",
            "OG0000680_canonical_HypA_haplotypes_v01.faa",
        ),
        (
            "OG0002535",
            "OG0002535_MCRII_linked_HypA_haplotypes_v01.faa",
        ),
    ):
        subset = haplotypes[
            haplotypes[
                "family_id"
            ].eq(
                family_id
            )
        ]

        with (
            phylo_dir
            / filename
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
                            "haplotype_id"
                        ],
                        description=(
                            f"instances={row['protein_instances']} "
                            f"clusters={row['ANI_clusters']}"
                        ),
                    )
                    for _, row
                    in subset.iterrows()
                ],
                handle,
                "fasta",
            )

    genome_copy = (
        hypa_hits.groupby(
            [
                "analysis_id",
                "family_id",
            ]
        )
        .size()
        .unstack(
            fill_value=0
        )
        .reset_index()
    )
    genome_copy = genome_copy.merge(
        manifest[
            [
                "analysis_id",
                "cluster_id",
                "assigned_species",
                "MCR_state_v01",
                "checkm2_quality_tier",
                "checkm2_completeness",
            ]
        ],
        on="analysis_id",
        how="left",
        validate="one_to_one",
    )
    genome_copy[
        "HypA_copy_architecture"
    ] = np.select(
        [
            genome_copy[
                "OG0000680"
            ].gt(
                0
            )
            & genome_copy[
                "OG0002535"
            ].gt(
                0
            ),
            genome_copy[
                "OG0000680"
            ].gt(
                0
            ),
            genome_copy[
                "OG0002535"
            ].gt(
                0
            ),
        ],
        [
            "CANONICAL_PLUS_MCRII_LINKED",
            "CANONICAL_ONLY",
            "MCRII_LINKED_ONLY",
        ],
        default="NO_K04651",
    )
    genome_copy.to_csv(
        input_dir
        / "K04651_HypA_copy_architecture_by_genome_v01.tsv",
        sep="\t",
        index=False,
    )

    cluster_copy = (
        genome_copy.groupby(
            "cluster_id",
            as_index=False,
        )
        .agg(
            genomes_with_K04651=(
                "analysis_id",
                "nunique",
            ),
            canonical_protein_copies=(
                "OG0000680",
                "sum",
            ),
            linked_protein_copies=(
                "OG0002535",
                "sum",
            ),
            genomes_with_both=(
                "HypA_copy_architecture",
                lambda values: int(
                    (
                        values
                        == "CANONICAL_PLUS_MCRII_LINKED"
                    ).sum()
                ),
            ),
            assigned_species=(
                "assigned_species",
                "first",
            ),
            MCR_state_v01=(
                "MCR_state_v01",
                "first",
            ),
        )
    )
    cluster_copy.to_csv(
        input_dir
        / "K04651_HypA_copy_architecture_by_cluster_v01.tsv",
        sep="\t",
        index=False,
    )

    trait_table = cluster_covariates[
        [
            "cluster_id",
            "species_tree_tip",
            "GTDB_species",
            "MCR_state_v01",
            "has_MCRII_MrtA_like_McrA_bool",
            "has_mcrDG_fusion_bool",
            "is_C452A_cluster",
            "cluster_size_numeric",
            "maximum_completeness",
        ]
    ].copy()
    linked_clusters = set(
        hypa_hits.loc[
            hypa_hits[
                "family_id"
            ].eq(
                "OG0002535"
            ),
            "cluster_id",
        ]
    )
    canonical_clusters = set(
        hypa_hits.loc[
            hypa_hits[
                "family_id"
            ].eq(
                "OG0000680"
            ),
            "cluster_id",
        ]
    )
    trait_table[
        "OG0002535_linked_HypA_present"
    ] = trait_table[
        "cluster_id"
    ].isin(
        linked_clusters
    )
    trait_table[
        "OG0000680_canonical_HypA_present"
    ] = trait_table[
        "cluster_id"
    ].isin(
        canonical_clusters
    )
    trait_table[
        "MCRII_present"
    ] = trait_table[
        "MCR_state_v01"
    ].isin(
        [
            "MCRI_AND_MCRII_DUAL",
            "MCRII_ONLY",
        ]
    )
    trait_table.to_csv(
        input_dir
        / "HypA_MCRII_species_tree_trait_matrix_v01.tsv",
        sep="\t",
        index=False,
    )

    # Extract the HypA-mcrB intergenic and upstream promoter windows.
    regulatory_rows = []
    intergenic_records = []
    hypa_promoter_records = []
    mcrb_promoter_records = []

    for locus_id, group in synteny.groupby(
        "MCR_locus_id",
        sort=True,
    ):
        hypa = group[
            group[
                "family_id"
            ].eq(
                "OG0002535"
            )
        ]
        mcrb = group[
            group[
                "MCR_gene_name"
            ].eq(
                "mcrB"
            )
        ]

        if len(
            hypa
        ) != 1 or len(
            mcrb
        ) != 1:
            raise SystemExit(
                f"Expected one HypA and one mcrB in "
                f"{locus_id}"
            )

        hypa = hypa.iloc[
            0
        ]
        mcrb = mcrb.iloc[
            0
        ]

        if (
            hypa[
                "gene_strand"
            ]
            != mcrb[
                "gene_strand"
            ]
        ):
            raise SystemExit(
                f"HypA and mcrB strand mismatch in "
                f"{locus_id}"
            )

        analysis_id = hypa[
            "analysis_id"
        ]
        contig_id = hypa[
            "contig_id"
        ]
        genome = Path(
            manifest_index.loc[
                analysis_id,
                "preferred_genome_fasta",
            ]
        )
        contig_sequences = load_contigs(
            genome,
            {
                contig_id,
            },
        )

        if contig_id not in contig_sequences:
            raise SystemExit(
                f"Contig {contig_id} not found in "
                f"{genome}"
            )

        contig = contig_sequences[
            contig_id
        ]
        strand = hypa[
            "gene_strand"
        ]
        hypa_start = int(
            hypa[
                "gene_start"
            ]
        )
        hypa_end = int(
            hypa[
                "gene_end"
            ]
        )
        mcrb_start = int(
            mcrb[
                "gene_start"
            ]
        )
        mcrb_end = int(
            mcrb[
                "gene_end"
            ]
        )

        if strand == "+":
            interval_start = (
                hypa_end
                + 1
            )
            interval_end = (
                mcrb_start
                - 1
            )
            intergenic = contig[
                interval_start - 1:
                interval_end
            ]
        else:
            interval_start = (
                mcrb_end
                + 1
            )
            interval_end = (
                hypa_start
                - 1
            )
            intergenic = reverse_complement(
                contig[
                    interval_start - 1:
                    interval_end
                ]
            )

        hypa_promoter, (
            hypa_promoter_start
        ), (
            hypa_promoter_end
        ) = oriented_feature_upstream(
            contig,
            hypa_start,
            hypa_end,
            strand,
            args.promoter_window_bp,
        )
        mcrb_promoter, (
            mcrb_promoter_start
        ), (
            mcrb_promoter_end
        ) = oriented_feature_upstream(
            contig,
            mcrb_start,
            mcrb_end,
            strand,
            args.promoter_window_bp,
        )
        cluster_id = hypa[
            "ANI_cluster_id"
        ]
        identifier = (
            f"{cluster_id}|{locus_id}"
        )

        regulatory_rows.append(
            {
                "cluster_id": (
                    cluster_id
                ),
                "MCR_locus_id": (
                    locus_id
                ),
                "analysis_id": (
                    analysis_id
                ),
                "assigned_species": (
                    hypa[
                        "assigned_species"
                    ]
                ),
                "contig_id": (
                    contig_id
                ),
                "strand": strand,
                "HypA_start": (
                    hypa_start
                ),
                "HypA_end": (
                    hypa_end
                ),
                "mcrB_start": (
                    mcrb_start
                ),
                "mcrB_end": (
                    mcrb_end
                ),
                "intergenic_genomic_start": (
                    interval_start
                ),
                "intergenic_genomic_end": (
                    interval_end
                ),
                "intergenic_length_bp": len(
                    intergenic
                ),
                "intergenic_sequence_sha256": (
                    hashlib.sha256(
                        intergenic.encode(
                            "utf-8"
                        )
                    ).hexdigest()
                ),
                "HypA_promoter_window_bp": len(
                    hypa_promoter
                ),
                "HypA_promoter_genomic_start": (
                    hypa_promoter_start
                ),
                "HypA_promoter_genomic_end": (
                    hypa_promoter_end
                ),
                "mcrB_promoter_window_bp": len(
                    mcrb_promoter
                ),
                "mcrB_promoter_genomic_start": (
                    mcrb_promoter_start
                ),
                "mcrB_promoter_genomic_end": (
                    mcrb_promoter_end
                ),
                "intergenic_sequence": (
                    intergenic
                ),
                "HypA_upstream_sequence": (
                    hypa_promoter
                ),
                "mcrB_upstream_sequence": (
                    mcrb_promoter
                ),
            }
        )
        intergenic_records.append(
            SeqRecord(
                Seq(
                    intergenic
                ),
                id=identifier,
                description=(
                    f"strand={strand} "
                    f"length={len(intergenic)}"
                ),
            )
        )
        hypa_promoter_records.append(
            SeqRecord(
                Seq(
                    hypa_promoter
                ),
                id=identifier,
                description=(
                    f"target=HypA "
                    f"window={len(hypa_promoter)}"
                ),
            )
        )
        mcrb_promoter_records.append(
            SeqRecord(
                Seq(
                    mcrb_promoter
                ),
                id=identifier,
                description=(
                    f"target=mcrB "
                    f"window={len(mcrb_promoter)}"
                ),
            )
        )

    regulatory = pd.DataFrame(
        regulatory_rows
    )

    if len(
        regulatory
    ) != 8:
        raise SystemExit(
            "Expected eight regulatory intervals"
        )

    regulatory.drop(
        columns=[
            "intergenic_sequence",
            "HypA_upstream_sequence",
            "mcrB_upstream_sequence",
        ]
    ).to_csv(
        regulatory_dir
        / "HypA_mcrB_regulatory_interval_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    for filename, records in (
        (
            "HypA_mcrB_full_intergenic_oriented_v01.fna",
            intergenic_records,
        ),
        (
            "HypA_upstream_300bp_oriented_v01.fna",
            hypa_promoter_records,
        ),
        (
            "mcrB_upstream_300bp_oriented_v01.fna",
            mcrb_promoter_records,
        ),
    ):
        with (
            regulatory_dir
            / filename
        ).open(
            "w",
            encoding="utf-8",
        ) as handle:
            SeqIO.write(
                records,
                handle,
                "fasta",
            )

    # Copy existing compact data needed for conditional analysis.
    for source, destination in (
        (
            cluster_presence_path,
            input_dir
            / "targeted_KOfam_cluster_presence_matrix_v01.tsv",
        ),
        (
            module_burden_path,
            input_dir
            / "targeted_module_burden_by_cluster_v01.tsv",
        ),
        (
            ko_association_path,
            input_dir
            / "targeted_KO_MCRII_vs_MCRI_associations_v01.tsv",
        ),
        (
            hypa_distance_path,
            input_dir
            / "OG0002535_cluster_p_distance_matrix_v01.tsv",
        ),
        (
            mcra_distance_path,
            input_dir
            / "MCRII_McrA_cluster_p_distance_matrix_v01.tsv",
        ),
        (
            species_distance_path,
            input_dir
            / "species_tree_8cluster_patristic_distance_matrix_v01.tsv",
        ),
        (
            tree_path,
            input_dir
            / "Methanobrevibacter146_species_tree_v01.treefile",
        ),
        (
            pair_registry_path,
            input_dir
            / "HypA_McrA_cluster_pair_registry_v01.tsv",
        ),
        (
            family_diversity_path,
            input_dir
            / "K04651_HypA_family_diversity_v01.tsv",
        ),
    ):
        destination.write_bytes(
            source.read_bytes()
        )

    qa_rows = [
        *[
            (
                metric,
                value,
            )
            for metric, value in (
                observed.items()
            )
        ],
        (
            "canonical_HypA_exact_haplotypes",
            int(
                haplotypes[
                    "family_id"
                ].eq(
                    "OG0000680"
                ).sum()
            ),
        ),
        (
            "linked_HypA_exact_haplotypes",
            int(
                haplotypes[
                    "family_id"
                ].eq(
                    "OG0002535"
                ).sum()
            ),
        ),
        (
            "regulatory_intervals",
            len(
                regulatory
            ),
        ),
        (
            "minimum_intergenic_length_bp",
            int(
                regulatory[
                    "intergenic_length_bp"
                ].min()
            ),
        ),
        (
            "maximum_intergenic_length_bp",
            int(
                regulatory[
                    "intergenic_length_bp"
                ].max()
            ),
        ),
        (
            "promoter_window_requested_bp",
            args.promoter_window_bp,
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10h_input_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "all_398_sequences_recovered": (
            len(
                sequence_map
            )
            == 398
        ),
        "two_K04651_families": (
            sequence_table[
                "family_id"
            ].nunique()
            == 2
        ),
        "all_linked_genomes_also_have_canonical_HypA": (
            observed[
                "linked_genomes_with_canonical_copy"
            ]
            == 16
        ),
        "eight_regulatory_intervals": (
            len(
                regulatory
            )
            == 8
        ),
        "all_intergenic_sequences_nonempty": (
            regulatory[
                "intergenic_length_bp"
            ].gt(
                0
            ).all()
        ),
        "species_tree_trait_rows_146": (
            len(
                trait_table
            )
            == 146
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
        / "phase10h_input_expected_checks_v01.tsv",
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
            "Phase 10H input checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10H input QA:"
    )

    for metric, value in (
        qa_rows
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] HypA paralog, regulatory and "
        "species-tree trait inputs were prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
