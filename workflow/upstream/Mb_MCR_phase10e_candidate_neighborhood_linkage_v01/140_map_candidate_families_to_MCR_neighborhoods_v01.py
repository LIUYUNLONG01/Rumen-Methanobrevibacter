#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


FROZEN_EXPECTED = {
    "candidate_rows": 404,
    "candidate_unique_families": 388,
    "formal_nonMCR_unique_families": 21,
    "Tier1_unique_families": 12,
    "Tier2_unique_families": 9,
    "C452A_exploratory_nonMCR_families": 34,
    "fusion_exploratory_nonMCR_families": 330,
    "curated_MCR_families": 3,
    "strict_McrABG_loci": 222,
    "MCRI_strict_loci": 197,
    "MCRII_strict_loci": 25,
}

QUALITY_SCORE = {
    "HQ_ANALYSIS_90_5": 3,
    "MQ_ANALYSIS_70_10": 2,
    "BELOW_MQ": 1,
}

CONTRAST_PRIORITY = {
    "MCRII_PRESENT_vs_MCRI_ONLY": 1,
    "DUAL_vs_MCRI_ONLY": 2,
    "MCRII_ONLY_vs_MCRI_ONLY": 3,
    "C452A_vs_CANONICAL_MCRII": 4,
    "MCRDG_FUSION_vs_OTHER_MCRII": 5,
}

TIER_PRIORITY = {
    "MCR_locus_positive_control": 0,
    "Tier1_robust_phylogeny_supported": 1,
    "Tier2_nominal_phylogeny_supported": 2,
    "Tier3_lineage_associated_only": 3,
    "exploratory_large_effect_pattern": 4,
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


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def parse_attributes(
    text: str,
) -> dict[str, str]:
    output = {}

    for field in text.split(";"):
        field = field.strip()

        if not field:
            continue

        if "=" in field:
            key, value = field.split(
                "=",
                1,
            )
            output[
                key.strip()
            ] = value.strip()

    return output


def protein_ordinal(
    protein_id: str,
) -> int | None:
    match = re.search(
        r"_(\d+)$",
        protein_id,
    )

    if match:
        return int(
            match.group(1)
        )

    return None


def parse_gff(
    path: Path,
    analysis_id: str,
) -> pd.DataFrame:
    rows = []

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if (
                not line
                or line.startswith("#")
            ):
                continue

            fields = line.rstrip(
                "\n"
            ).split("\t")

            if (
                len(fields) < 9
                or fields[2] != "CDS"
            ):
                continue

            attributes = parse_attributes(
                fields[8]
            )
            identifiers = [
                attributes.get(
                    key,
                    "",
                )
                for key in (
                    "ID",
                    "protein_id",
                    "Name",
                    "Parent",
                )
            ]
            identifier = next(
                (
                    value
                    for value in identifiers
                    if value
                ),
                "",
            )

            rows.append(
                {
                    "analysis_id": (
                        analysis_id
                    ),
                    "contig_id": (
                        fields[0]
                    ),
                    "gene_start": int(
                        fields[3]
                    ),
                    "gene_end": int(
                        fields[4]
                    ),
                    "gene_strand": (
                        fields[6]
                    ),
                    "gene_phase": (
                        fields[7]
                    ),
                    "gff_identifier": (
                        identifier
                    ),
                    "gff_attributes": (
                        fields[8]
                    ),
                }
            )

    table = pd.DataFrame(
        rows
    )

    if table.empty:
        raise RuntimeError(
            f"No CDS features found in {path}"
        )

    table = table.sort_values(
        [
            "contig_id",
            "gene_start",
            "gene_end",
        ]
    ).reset_index(
        drop=True
    )
    table[
        "contig_CDS_ordinal"
    ] = (
        table.groupby(
            "contig_id"
        ).cumcount()
        + 1
    )

    return table


def assign_protein_ids_to_gff(
    gff: pd.DataFrame,
    protein_ids: list[str],
) -> pd.DataFrame:
    exact_lookup = {
        identifier: index
        for index, identifier
        in enumerate(
            gff[
                "gff_identifier"
            ]
        )
        if identifier
    }
    coordinate_rows = []
    used_gff_rows: set[int] = set()

    for protein_id in protein_ids:
        row_index = exact_lookup.get(
            protein_id
        )
        method = (
            "GFF_ATTRIBUTE_EXACT"
        )

        if row_index is None:
            contig_id = protein_id.rsplit(
                "_",
                1,
            )[
                0
            ]
            ordinal = protein_ordinal(
                protein_id
            )
            candidates = gff[
                gff[
                    "contig_id"
                ].eq(
                    contig_id
                )
            ]

            if (
                ordinal is not None
                and not candidates.empty
            ):
                ordinal_match = candidates[
                    candidates[
                        "contig_CDS_ordinal"
                    ].eq(
                        ordinal
                    )
                ]

                if len(
                    ordinal_match
                ) == 1:
                    row_index = int(
                        ordinal_match.index[
                            0
                        ]
                    )
                    method = (
                        "CONTIG_ORDINAL_FALLBACK"
                    )

        if row_index is None:
            coordinate_rows.append(
                {
                    "protein_id": (
                        protein_id
                    ),
                    "coordinate_mapping_status": (
                        "UNMAPPED"
                    ),
                }
            )
            continue

        if row_index in used_gff_rows:
            coordinate_rows.append(
                {
                    "protein_id": (
                        protein_id
                    ),
                    "coordinate_mapping_status": (
                        "DUPLICATE_GFF_ROW"
                    ),
                }
            )
            continue

        used_gff_rows.add(
            row_index
        )
        row = gff.loc[
            row_index
        ]
        coordinate_rows.append(
            {
                "protein_id": (
                    protein_id
                ),
                "coordinate_mapping_status": (
                    "MAPPED"
                ),
                "coordinate_mapping_method": (
                    method
                ),
                "analysis_id": (
                    row[
                        "analysis_id"
                    ]
                ),
                "contig_id": (
                    row[
                        "contig_id"
                    ]
                ),
                "gene_start": int(
                    row[
                        "gene_start"
                    ]
                ),
                "gene_end": int(
                    row[
                        "gene_end"
                    ]
                ),
                "gene_strand": (
                    row[
                        "gene_strand"
                    ]
                ),
                "contig_CDS_ordinal": int(
                    row[
                        "contig_CDS_ordinal"
                    ]
                ),
            }
        )

    return pd.DataFrame(
        coordinate_rows
    )


def interval_distance(
    start_a: int,
    end_a: int,
    start_b: int,
    end_b: int,
) -> int:
    if (
        end_a < start_b
    ):
        return (
            start_b
            - end_a
            - 1
        )

    if (
        end_b < start_a
    ):
        return (
            start_a
            - end_b
            - 1
        )

    return 0


def lineage_label(
    row: pd.Series,
) -> str:
    if bool_value(
        row.get(
            "is_MCRII_like",
            False,
        )
    ):
        return "MCRII"

    if bool_value(
        row.get(
            "is_MCRI_like",
            False,
        )
    ):
        return "MCRI"

    return "UNRESOLVED"


def candidate_family_registry(
    candidates: pd.DataFrame,
) -> pd.DataFrame:
    rows = []

    for family_id, group in candidates.groupby(
        "family_id",
        sort=True,
    ):
        formal_non_mcr = group[
            group[
                "formal_inference"
            ].map(
                bool_value
            )
            & (
                ~group[
                    "is_curated_MCR_family"
                ].map(
                    bool_value
                )
            )
        ]
        tiers = sorted(
            set(
                group[
                    "candidate_tier_v01"
                ]
            ),
            key=lambda value: (
                TIER_PRIORITY.get(
                    value,
                    99,
                ),
                value,
            ),
        )
        contrasts = sorted(
            set(
                group[
                    "contrast_id"
                ]
            ),
            key=lambda value: (
                CONTRAST_PRIORITY.get(
                    value,
                    99,
                ),
                value,
            ),
        )

        if group[
            "is_curated_MCR_family"
        ].map(
            bool_value
        ).any():
            priority = (
                "P0_MCR_LOCUS_CONTROL"
            )
        elif group[
            "candidate_tier_v01"
        ].eq(
            "Tier1_robust_phylogeny_supported"
        ).any():
            priority = (
                "P1_FORMAL_TIER1"
            )
        elif group[
            "candidate_tier_v01"
        ].eq(
            "Tier2_nominal_phylogeny_supported"
        ).any():
            priority = (
                "P2_FORMAL_TIER2"
            )
        elif group[
            "contrast_id"
        ].eq(
            "C452A_vs_CANONICAL_MCRII"
        ).any():
            priority = (
                "P3_C452A_EXPLORATORY"
            )
        elif group[
            "contrast_id"
        ].eq(
            "MCRDG_FUSION_vs_OTHER_MCRII"
        ).any():
            priority = (
                "P4_FUSION_EXPLORATORY"
            )
        else:
            priority = (
                "P5_OTHER"
            )

        rows.append(
            {
                "family_id": (
                    family_id
                ),
                "family_source": (
                    group[
                        "family_source"
                    ].iloc[
                        0
                    ]
                ),
                "priority_class": (
                    priority
                ),
                "candidate_tiers": ";".join(
                    tiers
                ),
                "contrasts": ";".join(
                    contrasts
                ),
                "formal_nonMCR_candidate": (
                    not formal_non_mcr.empty
                ),
                "is_curated_MCR_family": bool(
                    group[
                        "is_curated_MCR_family"
                    ].map(
                        bool_value
                    ).any()
                ),
                "MCR_subunits": ";".join(
                    sorted(
                        {
                            value
                            for value
                            in group[
                                "MCR_subunits"
                            ]
                            if value
                        }
                    )
                ),
                "maximum_absolute_prevalence_difference": float(
                    group[
                        "prevalence_difference"
                    ].abs().max()
                ),
                "minimum_fisher_q": float(
                    group[
                        "fisher_q_BH"
                    ].min()
                ),
                "minimum_phylo_bootstrap_q": float(
                    group[
                        "phylo_weighted_bootstrap_q_BH"
                    ].dropna().min()
                )
                if group[
                    "phylo_weighted_bootstrap_q_BH"
                ].notna().any()
                else float(
                    "nan"
                ),
            }
        )

    return pd.DataFrame(
        rows
    )


def choose_representatives(
    instances: pd.DataFrame,
    sequence_lengths: dict[
        str,
        int,
    ],
) -> pd.DataFrame:
    rows = []

    for family_id, group in instances.groupby(
        "family_id",
        sort=True,
    ):
        group = group.copy()
        group[
            "protein_length_aa"
        ] = group[
            "protein_id"
        ].map(
            sequence_lengths
        )
        median_length = float(
            group[
                "protein_length_aa"
            ].median()
        )
        group[
            "length_deviation"
        ] = (
            group[
                "protein_length_aa"
            ]
            - median_length
        ).abs()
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
            "context_rep_score"
        ] = group[
            "is_MCR_context_representative"
        ].map(
            bool_value
        ).astype(
            int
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
            "checkm2_completeness_numeric"
        ] = pd.to_numeric(
            group[
                "checkm2_completeness"
            ],
            errors="coerce",
        )

        group = group.sort_values(
            [
                "quality_score",
                "context_rep_score",
                "genome_rep_score",
                "checkm2_completeness_numeric",
                "length_deviation",
                "protein_id",
            ],
            ascending=[
                False,
                False,
                False,
                False,
                True,
                True,
            ],
        )
        selected = group.iloc[
            0
        ]

        rows.append(
            {
                "family_id": (
                    family_id
                ),
                "representative_protein_id": (
                    selected[
                        "protein_id"
                    ]
                ),
                "representative_analysis_id": (
                    selected[
                        "analysis_id"
                    ]
                ),
                "representative_cluster_id": (
                    selected[
                        "cluster_id"
                    ]
                ),
                "representative_species": (
                    selected[
                        "assigned_species"
                    ]
                ),
                "representative_quality_tier": (
                    selected[
                        "checkm2_quality_tier"
                    ]
                ),
                "representative_completeness": (
                    selected[
                        "checkm2_completeness"
                    ]
                ),
                "representative_is_MCR_context_rep": (
                    selected[
                        "is_MCR_context_representative"
                    ]
                ),
                "representative_length_aa": (
                    selected[
                        "protein_length_aa"
                    ]
                ),
                "family_median_length_aa": (
                    median_length
                ),
                "family_protein_instances": len(
                    group
                ),
                "family_genomes": group[
                    "analysis_id"
                ].nunique(),
                "family_ANI_clusters": group[
                    "cluster_id"
                ].nunique(),
            }
        )

    return pd.DataFrame(
        rows
    )


def linkage_classification(
    row: pd.Series,
) -> str:
    if bool_value(
        row[
            "is_curated_MCR_family"
        ]
    ):
        return "DIRECT_MCR_FAMILY_CONTROL"

    priority = row[
        "priority_class"
    ]
    linked_clusters = int(
        row[
            "MCRII_clusters_with_family_within20kb"
        ]
    )
    positive_clusters = int(
        row[
            "MCRII_positive_family_clusters"
        ]
    )
    linked_fraction = (
        linked_clusters
        / positive_clusters
        if positive_clusters
        else 0.0
    )
    linked_species = int(
        row[
            "MCRII_species_with_family_within20kb"
        ]
    )

    if priority in {
        "P1_FORMAL_TIER1",
        "P2_FORMAL_TIER2",
    }:
        if (
            linked_clusters >= 3
            and linked_fraction >= 0.50
            and linked_species >= 2
        ):
            return (
                "REPEATED_MCRII_NEIGHBORHOOD_LINKED"
            )

        if (
            linked_clusters >= 2
            and linked_fraction >= 0.33
        ):
            return (
                "POSSIBLE_MCRII_NEIGHBORHOOD_LINKED"
            )

        return (
            "DISTAL_OR_LINEAGE_ASSOCIATED"
        )

    if (
        priority
        == "P3_C452A_EXPLORATORY"
    ):
        c452_linked = int(
            row[
                "C452A_clusters_with_family_within20kb"
            ]
        )

        if c452_linked >= 2:
            return (
                "C452A_NEIGHBORHOOD_PATTERN"
            )

        return (
            "C452A_DISTAL_PATTERN"
        )

    if (
        priority
        == "P4_FUSION_EXPLORATORY"
    ):
        fusion_linked = int(
            row[
                "fusion_clusters_with_family_within20kb"
            ]
        )

        if fusion_linked >= 2:
            return (
                "FUSION_NEIGHBORHOOD_PATTERN"
            )

        return (
            "FUSION_LINEAGE_PATTERN"
        )

    return "UNCLASSIFIED"


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--window-bp",
        type=int,
        default=20000,
    )
    parser.add_argument(
        "--skip-frozen-count-checks",
        action="store_true",
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    base = (
        analysis
        / "20_rumen_pangenome"
    )
    candidates_path = (
        base
        / "06_MCR_state_family_association"
        / "03_candidates"
        / "MCR_state_candidate_families_v01.tsv"
    )
    patterns_path = (
        base
        / "06_MCR_state_family_association"
        / "03_candidates"
        / "MCR_state_candidate_presence_pattern_modules_v01.tsv"
    )
    protein_map_path = (
        base
        / "04_orthogroups"
        / "02_family_matrices"
        / "protein_to_family_map_v01.tsv.gz"
    )
    manifest_path = (
        base
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    cluster_state_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    )
    mcrabg_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrABG222_with_cluster_species_v01.tsv"
    )
    mcra_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )

    required = [
        candidates_path,
        patterns_path,
        protein_map_path,
        manifest_path,
        cluster_state_path,
        mcrabg_path,
        mcra_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    candidates = read_tsv(
        candidates_path
    )
    patterns = read_tsv(
        patterns_path
    )
    protein_map = read_tsv(
        protein_map_path,
        dtype=str,
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    cluster_states = read_tsv(
        cluster_state_path,
        dtype=str,
    )
    mcrabg = read_tsv(
        mcrabg_path,
        dtype=str,
    )
    mcra = read_tsv(
        mcra_path,
        dtype=str,
    )

    registry = candidate_family_registry(
        candidates
    )
    candidate_families = set(
        registry[
            "family_id"
        ]
    )

    formal_non_mcr = registry[
        registry[
            "formal_nonMCR_candidate"
        ].map(
            bool_value
        )
    ]

    frozen_observed = {
        "candidate_rows": len(
            candidates
        ),
        "candidate_unique_families": len(
            registry
        ),
        "formal_nonMCR_unique_families": len(
            formal_non_mcr
        ),
        "Tier1_unique_families": registry[
            "candidate_tiers"
        ].str.contains(
            "Tier1_robust_phylogeny_supported"
        ).sum(),
        "Tier2_unique_families": registry[
            "candidate_tiers"
        ].str.contains(
            "Tier2_nominal_phylogeny_supported"
        ).sum(),
        "C452A_exploratory_nonMCR_families": registry[
            registry[
                "priority_class"
            ].eq(
                "P3_C452A_EXPLORATORY"
            )
        ].shape[
            0
        ],
        "fusion_exploratory_nonMCR_families": registry[
            registry[
                "priority_class"
            ].eq(
                "P4_FUSION_EXPLORATORY"
            )
        ].shape[
            0
        ],
        "curated_MCR_families": registry[
            "is_curated_MCR_family"
        ].map(
            bool_value
        ).sum(),
        "strict_McrABG_loci": len(
            mcrabg
        ),
        "MCRI_strict_loci": mcrabg[
            "is_MCRI_like"
        ].map(
            bool_value
        ).sum(),
        "MCRII_strict_loci": mcrabg[
            "is_MCRII_like"
        ].map(
            bool_value
        ).sum(),
    }

    if not args.skip_frozen_count_checks:
        for metric, expected in (
            FROZEN_EXPECTED.items()
        ):
            observed = int(
                frozen_observed[
                    metric
                ]
            )

            if observed != expected:
                raise SystemExit(
                    f"Frozen Phase 10D count changed "
                    f"for {metric}: expected={expected}; "
                    f"observed={observed}"
                )

    selected_proteins = protein_map[
        protein_map[
            "family_id"
        ].isin(
            candidate_families
        )
    ].copy()

    if selected_proteins.empty:
        raise SystemExit(
            "No proteins were found for candidate families"
        )

    manifest_index = manifest.set_index(
        "analysis_id"
    )

    selected_proteins = selected_proteins.merge(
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
                "prodigal_faa",
                "prodigal_gff",
                "MCR_state_v01",
                "primary_MCRII_McrA_haplotype",
                "has_mcrDG_fusion",
            ]
        ],
        on="analysis_id",
        how="left",
        validate="many_to_one",
    )

    if selected_proteins[
        "prodigal_gff"
    ].eq("").any():
        raise SystemExit(
            "Some candidate proteins lack GFF paths"
        )

    protein_ids_by_genome = (
        selected_proteins.groupby(
            "analysis_id"
        )[
            "protein_id"
        ].apply(
            list
        ).to_dict()
    )

    gff_cache: dict[
        str,
        pd.DataFrame,
    ] = {}
    coordinate_tables = []

    for analysis_id, protein_ids in (
        protein_ids_by_genome.items()
    ):
        gff_path = Path(
            manifest_index.loc[
                analysis_id,
                "prodigal_gff",
            ]
        )
        gff_table = parse_gff(
            gff_path,
            analysis_id,
        )
        gff_cache[
            analysis_id
        ] = gff_table
        coordinate_tables.append(
            assign_protein_ids_to_gff(
                gff_table,
                protein_ids,
            )
        )

    coordinates = pd.concat(
        coordinate_tables,
        ignore_index=True,
    )

    selected_proteins = (
        selected_proteins.merge(
            coordinates,
            on=[
                "protein_id",
                "analysis_id",
            ],
            how="left",
            validate="one_to_one",
            suffixes=(
                "",
                "_coordinate",
            ),
        )
    )

    unmapped = selected_proteins[
        ~selected_proteins[
            "coordinate_mapping_status"
        ].eq(
            "MAPPED"
        )
    ]

    if not unmapped.empty:
        raise SystemExit(
            f"{len(unmapped)} candidate proteins "
            "could not be mapped to GFF coordinates. "
            "See protein IDs: "
            + ", ".join(
                unmapped[
                    "protein_id"
                ].head(
                    10
                )
            )
        )

    sequence_map: dict[
        str,
        str,
    ] = {}

    for analysis_id, protein_ids in (
        protein_ids_by_genome.items()
    ):
        faa_path = Path(
            manifest_index.loc[
                analysis_id,
                "prodigal_faa",
            ]
        )
        wanted = set(
            protein_ids
        )

        with faa_path.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as handle:
            for record in SeqIO.parse(
                handle,
                "fasta",
            ):
                if record.id in wanted:
                    sequence_map[
                        record.id
                    ] = str(
                        record.seq
                    ).upper()

    missing_sequences = sorted(
        set(
            selected_proteins[
                "protein_id"
            ]
        )
        - set(
            sequence_map
        )
    )

    if missing_sequences:
        raise SystemExit(
            "Candidate protein sequences were not recovered: "
            + ", ".join(
                missing_sequences[
                    :10
                ]
            )
        )

    strict_loci = mcrabg.copy()
    strict_loci[
        "MCR_lineage"
    ] = strict_loci.apply(
        lineage_label,
        axis=1,
    )
    strict_loci = strict_loci.rename(
        columns={
            "locus_id": (
                "MCR_locus_id"
            ),
            "cluster_id": (
                "ANI_cluster_id"
            ),
        }
    )

    strict_locus_ids = set(
        strict_loci[
            "MCR_locus_id"
        ]
    )
    mcra_extra = mcra[
        ~mcra[
            "locus_id"
        ].isin(
            strict_locus_ids
        )
    ].copy()
    mcra_extra[
        "MCR_lineage"
    ] = mcra_extra.apply(
        lineage_label,
        axis=1,
    )
    mcra_extra_loci = pd.DataFrame(
        {
            "MCR_locus_id": (
                mcra_extra[
                    "locus_id"
                ]
            ),
            "analysis_id": (
                mcra_extra[
                    "analysis_id"
                ]
            ),
            "contig_id": (
                mcra_extra[
                    "contig_id"
                ]
            ),
            "locus_start": pd.to_numeric(
                mcra_extra[
                    "gene_start"
                ],
                errors="raise",
            ),
            "locus_end": pd.to_numeric(
                mcra_extra[
                    "gene_end"
                ],
                errors="raise",
            ),
            "locus_type": (
                mcra_extra[
                    "locus_type"
                ]
            ),
            "MCR_lineage": (
                mcra_extra[
                    "MCR_lineage"
                ]
            ),
            "mcrA_protein_id": (
                mcra_extra[
                    "protein_id"
                ]
            ),
            "ANI_cluster_id": (
                mcra_extra[
                    "cluster_id"
                ]
            ),
            "assigned_species": (
                mcra_extra[
                    "assigned_species"
                ]
            ),
            "strict_McrABG_locus": (
                False
            ),
        }
    )

    strict_locus_table = pd.DataFrame(
        {
            "MCR_locus_id": (
                strict_loci[
                    "MCR_locus_id"
                ]
            ),
            "analysis_id": (
                strict_loci[
                    "analysis_id"
                ]
            ),
            "contig_id": (
                strict_loci[
                    "contig_id"
                ]
            ),
            "locus_start": pd.to_numeric(
                strict_loci[
                    "locus_start"
                ],
                errors="raise",
            ),
            "locus_end": pd.to_numeric(
                strict_loci[
                    "locus_end"
                ],
                errors="raise",
            ),
            "locus_type": (
                strict_loci[
                    "locus_type"
                ]
            ),
            "MCR_lineage": (
                strict_loci[
                    "MCR_lineage"
                ]
            ),
            "mcrA_protein_id": (
                strict_loci[
                    "mcrA_protein_id"
                ]
            ),
            "ANI_cluster_id": (
                strict_loci[
                    "ANI_cluster_id"
                ]
            ),
            "assigned_species": (
                strict_loci[
                    "assigned_species"
                ]
            ),
            "strict_McrABG_locus": (
                True
            ),
        }
    )
    locus_table = pd.concat(
        [
            strict_locus_table,
            mcra_extra_loci,
        ],
        ignore_index=True,
    ).drop_duplicates(
        subset=[
            "MCR_locus_id",
        ]
    )

    mcra_coordinate = mcra[
        [
            "protein_id",
            "gene_start",
            "gene_end",
        ]
    ].rename(
        columns={
            "protein_id": (
                "mcrA_protein_id"
            ),
            "gene_start": (
                "mcrA_start"
            ),
            "gene_end": (
                "mcrA_end"
            ),
        }
    )
    locus_table = locus_table.merge(
        mcra_coordinate,
        on="mcrA_protein_id",
        how="left",
        validate="one_to_one",
    )

    loci_by_genome_contig = {
        key: group.copy()
        for key, group in locus_table.groupby(
            [
                "analysis_id",
                "contig_id",
            ]
        )
    }

    linkage_rows = []

    for _, protein in (
        selected_proteins.iterrows()
    ):
        key = (
            protein[
                "analysis_id"
            ],
            protein[
                "contig_id"
            ],
        )
        loci = loci_by_genome_contig.get(
            key
        )

        if loci is None:
            linkage_rows.append(
                {
                    "protein_id": (
                        protein[
                            "protein_id"
                        ]
                    ),
                    "same_contig_MCR_locus": (
                        False
                    ),
                }
            )
            continue

        for _, locus in loci.iterrows():
            distance = interval_distance(
                int(
                    protein[
                        "gene_start"
                    ]
                ),
                int(
                    protein[
                        "gene_end"
                    ]
                ),
                int(
                    locus[
                        "locus_start"
                    ]
                ),
                int(
                    locus[
                        "locus_end"
                    ]
                ),
            )
            mcra_distance = (
                interval_distance(
                    int(
                        protein[
                            "gene_start"
                        ]
                    ),
                    int(
                        protein[
                            "gene_end"
                        ]
                    ),
                    int(
                        locus[
                            "mcrA_start"
                        ]
                    ),
                    int(
                        locus[
                            "mcrA_end"
                        ]
                    ),
                )
                if (
                    pd.notna(
                        locus[
                            "mcrA_start"
                        ]
                    )
                    and pd.notna(
                        locus[
                            "mcrA_end"
                        ]
                    )
                )
                else float(
                    "nan"
                )
            )

            linkage_rows.append(
                {
                    "protein_id": (
                        protein[
                            "protein_id"
                        ]
                    ),
                    "same_contig_MCR_locus": (
                        True
                    ),
                    "MCR_locus_id": (
                        locus[
                            "MCR_locus_id"
                        ]
                    ),
                    "MCR_lineage": (
                        locus[
                            "MCR_lineage"
                        ]
                    ),
                    "MCR_locus_type": (
                        locus[
                            "locus_type"
                        ]
                    ),
                    "MCR_locus_start": int(
                        locus[
                            "locus_start"
                        ]
                    ),
                    "MCR_locus_end": int(
                        locus[
                            "locus_end"
                        ]
                    ),
                    "distance_to_MCR_locus_bp": (
                        distance
                    ),
                    "distance_to_mcrA_bp": (
                        mcra_distance
                    ),
                    "within_5kb_MCR_locus": (
                        distance
                        <= 5000
                    ),
                    "within_10kb_MCR_locus": (
                        distance
                        <= 10000
                    ),
                    "within_20kb_MCR_locus": (
                        distance
                        <= 20000
                    ),
                    "overlaps_MCR_locus_span": (
                        distance
                        == 0
                    ),
                    "strict_McrABG_locus": (
                        locus[
                            "strict_McrABG_locus"
                        ]
                    ),
                }
            )

    linkage = pd.DataFrame(
        linkage_rows
    )
    instance_linkage = selected_proteins.merge(
        linkage,
        on="protein_id",
        how="left",
        validate="one_to_many",
    )
    instance_linkage = instance_linkage.merge(
        registry,
        on="family_id",
        how="left",
        validate="many_to_one",
    )

    # Extract every gene within ±window around target MCR loci.
    protein_family_lookup = protein_map.set_index(
        "protein_id"
    )[
        "family_id"
    ].to_dict()
    mcr_gene_lookup = {
        row[
            "mcrA_protein_id"
        ]: "mcrA"
        for _, row in locus_table.iterrows()
        if row[
            "mcrA_protein_id"
        ]
    }

    for column, gene in (
        (
            "mcrB_protein_id",
            "mcrB",
        ),
        (
            "mcrG_protein_id",
            "mcrG",
        ),
        (
            "mcrDG_fusion_protein_id",
            "mcrDG_fusion",
        ),
    ):
        if column in strict_loci.columns:
            for value in strict_loci[
                column
            ]:
                if value:
                    mcr_gene_lookup[
                        value
                    ] = gene

    neighborhood_rows = []

    for _, locus in locus_table.iterrows():
        analysis_id = locus[
            "analysis_id"
        ]
        contig_id = locus[
            "contig_id"
        ]

        if analysis_id not in gff_cache:
            gff_path = Path(
                manifest_index.loc[
                    analysis_id,
                    "prodigal_gff",
                ]
            )
            gff_cache[
                analysis_id
            ] = parse_gff(
                gff_path,
                analysis_id,
            )

        gff = gff_cache[
            analysis_id
        ]
        window_start = max(
            1,
            int(
                locus[
                    "locus_start"
                ]
            )
            - args.window_bp,
        )
        window_end = (
            int(
                locus[
                    "locus_end"
                ]
            )
            + args.window_bp
        )
        genes = gff[
            gff[
                "contig_id"
            ].eq(
                contig_id
            )
            & gff[
                "gene_end"
            ].ge(
                window_start
            )
            & gff[
                "gene_start"
            ].le(
                window_end
            )
        ].copy()

        # Resolve GFF row to protein ID by exact ID, then ordinal.
        analysis_proteins = protein_map[
            protein_map[
                "analysis_id"
            ].eq(
                analysis_id
            )
        ][
            "protein_id"
        ].tolist()
        coordinate_map = (
            assign_protein_ids_to_gff(
                gff,
                analysis_proteins,
            )
        )
        coordinate_map = coordinate_map[
            coordinate_map[
                "coordinate_mapping_status"
            ].eq(
                "MAPPED"
            )
        ]
        row_lookup = {
            (
                row[
                    "contig_id"
                ],
                int(
                    row[
                        "contig_CDS_ordinal"
                    ]
                ),
            ): row[
                "protein_id"
            ]
            for _, row
            in coordinate_map.iterrows()
        }

        for _, gene_row in genes.iterrows():
            protein_id = row_lookup.get(
                (
                    gene_row[
                        "contig_id"
                    ],
                    int(
                        gene_row[
                            "contig_CDS_ordinal"
                        ]
                    ),
                ),
                "",
            )
            family_id = (
                protein_family_lookup.get(
                    protein_id,
                    "",
                )
            )
            distance = interval_distance(
                int(
                    gene_row[
                        "gene_start"
                    ]
                ),
                int(
                    gene_row[
                        "gene_end"
                    ]
                ),
                int(
                    locus[
                        "locus_start"
                    ]
                ),
                int(
                    locus[
                        "locus_end"
                    ]
                ),
            )
            neighborhood_rows.append(
                {
                    "MCR_locus_id": (
                        locus[
                            "MCR_locus_id"
                        ]
                    ),
                    "analysis_id": (
                        analysis_id
                    ),
                    "ANI_cluster_id": (
                        locus[
                            "ANI_cluster_id"
                        ]
                    ),
                    "assigned_species": (
                        locus[
                            "assigned_species"
                        ]
                    ),
                    "contig_id": (
                        contig_id
                    ),
                    "MCR_lineage": (
                        locus[
                            "MCR_lineage"
                        ]
                    ),
                    "MCR_locus_type": (
                        locus[
                            "locus_type"
                        ]
                    ),
                    "strict_McrABG_locus": (
                        locus[
                            "strict_McrABG_locus"
                        ]
                    ),
                    "window_bp": (
                        args.window_bp
                    ),
                    "protein_id": (
                        protein_id
                    ),
                    "family_id": (
                        family_id
                    ),
                    "gene_start": int(
                        gene_row[
                            "gene_start"
                        ]
                    ),
                    "gene_end": int(
                        gene_row[
                            "gene_end"
                        ]
                    ),
                    "gene_strand": (
                        gene_row[
                            "gene_strand"
                        ]
                    ),
                    "contig_CDS_ordinal": int(
                        gene_row[
                            "contig_CDS_ordinal"
                        ]
                    ),
                    "distance_to_MCR_locus_bp": (
                        distance
                    ),
                    "relative_to_locus": (
                        "UPSTREAM"
                        if (
                            int(
                                gene_row[
                                    "gene_end"
                                ]
                            )
                            < int(
                                locus[
                                    "locus_start"
                                ]
                            )
                        )
                        else (
                            "DOWNSTREAM"
                            if (
                                int(
                                    gene_row[
                                        "gene_start"
                                    ]
                                )
                                > int(
                                    locus[
                                        "locus_end"
                                    ]
                                )
                            )
                            else "INSIDE_LOCUS_SPAN"
                        )
                    ),
                    "is_MCR_gene": (
                        protein_id
                        in mcr_gene_lookup
                    ),
                    "MCR_gene_name": (
                        mcr_gene_lookup.get(
                            protein_id,
                            ""
                        )
                    ),
                    "is_candidate_family": (
                        family_id
                        in candidate_families
                    ),
                }
            )

    neighborhoods = pd.DataFrame(
        neighborhood_rows
    ).sort_values(
        [
            "MCR_locus_id",
            "gene_start",
        ]
    )
    neighborhoods[
        "locus_gene_order"
    ] = (
        neighborhoods.groupby(
            "MCR_locus_id"
        ).cumcount()
        + 1
    )

    cluster_states_index = cluster_states.set_index(
        "cluster_id"
    )
    c452_clusters = set(
        cluster_states[
            cluster_states[
                "primary_MCRII_McrA_haplotype"
            ].isin(
                {
                    "MCRA_HAP0021",
                    "MCRA_HAP0025",
                    "MCRA_HAP0054",
                }
            )
        ][
            "cluster_id"
        ]
    )
    fusion_clusters = set(
        cluster_states[
            cluster_states[
                "has_mcrDG_fusion"
            ].map(
                bool_value
            )
        ][
            "cluster_id"
        ]
    )

    cluster_linkage_rows = []

    for (
        family_id,
        cluster_id,
    ), group in instance_linkage.groupby(
        [
            "family_id",
            "cluster_id",
        ],
        sort=True,
    ):
        mcrii = group[
            group[
                "MCR_lineage"
            ].eq(
                "MCRII"
            )
        ]
        mcri = group[
            group[
                "MCR_lineage"
            ].eq(
                "MCRI"
            )
        ]
        cluster_linkage_rows.append(
            {
                "family_id": (
                    family_id
                ),
                "cluster_id": (
                    cluster_id
                ),
                "assigned_species": (
                    group[
                        "assigned_species"
                    ].iloc[
                        0
                    ]
                ),
                "MCR_state_v01": (
                    group[
                        "MCR_state_v01"
                    ].iloc[
                        0
                    ]
                ),
                "family_protein_instances": group[
                    "protein_id"
                ].nunique(),
                "family_genome_instances": group[
                    "analysis_id"
                ].nunique(),
                "same_contig_any_MCR": bool(
                    group[
                        "same_contig_MCR_locus"
                    ].fillna(
                        False
                    ).map(
                        bool_value
                    ).any()
                ),
                "minimum_distance_to_any_MCR_bp": float(
                    group[
                        "distance_to_MCR_locus_bp"
                    ].dropna().min()
                )
                if group[
                    "distance_to_MCR_locus_bp"
                ].notna().any()
                else float(
                    "nan"
                ),
                "same_contig_MCRII": (
                    not mcrii.empty
                ),
                "minimum_distance_to_MCRII_bp": float(
                    mcrii[
                        "distance_to_MCR_locus_bp"
                    ].dropna().min()
                )
                if mcrii[
                    "distance_to_MCR_locus_bp"
                ].notna().any()
                else float(
                    "nan"
                ),
                "within5kb_MCRII": bool(
                    mcrii[
                        "within_5kb_MCR_locus"
                    ].fillna(
                        False
                    ).map(
                        bool_value
                    ).any()
                ),
                "within10kb_MCRII": bool(
                    mcrii[
                        "within_10kb_MCR_locus"
                    ].fillna(
                        False
                    ).map(
                        bool_value
                    ).any()
                ),
                "within20kb_MCRII": bool(
                    mcrii[
                        "within_20kb_MCR_locus"
                    ].fillna(
                        False
                    ).map(
                        bool_value
                    ).any()
                ),
                "same_contig_MCRI": (
                    not mcri.empty
                ),
                "minimum_distance_to_MCRI_bp": float(
                    mcri[
                        "distance_to_MCR_locus_bp"
                    ].dropna().min()
                )
                if mcri[
                    "distance_to_MCR_locus_bp"
                ].notna().any()
                else float(
                    "nan"
                ),
                "within20kb_MCRI": bool(
                    mcri[
                        "within_20kb_MCR_locus"
                    ].fillna(
                        False
                    ).map(
                        bool_value
                    ).any()
                ),
                "is_C452A_cluster": (
                    cluster_id
                    in c452_clusters
                ),
                "is_fusion_cluster": (
                    cluster_id
                    in fusion_clusters
                ),
            }
        )

    cluster_linkage = pd.DataFrame(
        cluster_linkage_rows
    )

    family_linkage_rows = []

    for family_id, family_group in (
        cluster_linkage.groupby(
            "family_id",
            sort=True,
        )
    ):
        registry_row = registry[
            registry[
                "family_id"
            ].eq(
                family_id
            )
        ].iloc[
            0
        ]
        mcrii_positive = family_group[
            family_group[
                "MCR_state_v01"
            ].isin(
                [
                    "MCRI_AND_MCRII_DUAL",
                    "MCRII_ONLY",
                ]
            )
        ]
        mcri_only = family_group[
            family_group[
                "MCR_state_v01"
            ].eq(
                "MCRI_ONLY"
            )
        ]
        c452_group = family_group[
            family_group[
                "is_C452A_cluster"
            ]
        ]
        fusion_group = family_group[
            family_group[
                "is_fusion_cluster"
            ]
        ]

        row = {
            **registry_row.to_dict(),
            "family_positive_ANI_clusters": (
                family_group[
                    "cluster_id"
                ].nunique()
            ),
            "family_positive_species": (
                family_group[
                    "assigned_species"
                ].replace(
                    "",
                    "Unclassified",
                ).nunique()
            ),
            "MCRII_positive_family_clusters": (
                mcrii_positive[
                    "cluster_id"
                ].nunique()
            ),
            "MCRII_clusters_with_family_same_contig": int(
                mcrii_positive[
                    "same_contig_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
            "MCRII_clusters_with_family_within5kb": int(
                mcrii_positive[
                    "within5kb_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
            "MCRII_clusters_with_family_within10kb": int(
                mcrii_positive[
                    "within10kb_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
            "MCRII_clusters_with_family_within20kb": int(
                mcrii_positive[
                    "within20kb_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
            "MCRII_species_with_family_within20kb": (
                mcrii_positive[
                    mcrii_positive[
                        "within20kb_MCRII"
                    ].map(
                        bool_value
                    )
                ][
                    "assigned_species"
                ].replace(
                    "",
                    "Unclassified",
                ).nunique()
            ),
            "MCRII_median_minimum_distance_bp": float(
                mcrii_positive[
                    "minimum_distance_to_MCRII_bp"
                ].dropna().median()
            )
            if mcrii_positive[
                "minimum_distance_to_MCRII_bp"
            ].notna().any()
            else float(
                "nan"
            ),
            "MCRI_only_family_clusters": (
                mcri_only[
                    "cluster_id"
                ].nunique()
            ),
            "MCRI_only_clusters_with_family_within20kb": int(
                mcri_only[
                    "within20kb_MCRI"
                ].map(
                    bool_value
                ).sum()
            ),
            "C452A_family_positive_clusters": (
                c452_group[
                    "cluster_id"
                ].nunique()
            ),
            "C452A_clusters_with_family_within20kb": int(
                c452_group[
                    "within20kb_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
            "fusion_family_positive_clusters": (
                fusion_group[
                    "cluster_id"
                ].nunique()
            ),
            "fusion_clusters_with_family_within20kb": int(
                fusion_group[
                    "within20kb_MCRII"
                ].map(
                    bool_value
                ).sum()
            ),
        }
        family_linkage_rows.append(
            row
        )

    family_linkage = pd.DataFrame(
        family_linkage_rows
    )
    family_linkage[
        "MCRII_within20kb_fraction_among_positive_clusters"
    ] = np.divide(
        family_linkage[
            "MCRII_clusters_with_family_within20kb"
        ],
        family_linkage[
            "MCRII_positive_family_clusters"
        ],
        out=np.zeros(
            len(
                family_linkage
            ),
            dtype=float,
        ),
        where=(
            family_linkage[
                "MCRII_positive_family_clusters"
            ]
            > 0
        ),
    )
    family_linkage[
        "linkage_class_v01"
    ] = family_linkage.apply(
        linkage_classification,
        axis=1,
    )

    sequence_lengths = {
        protein_id: len(
            sequence
        )
        for protein_id, sequence
        in sequence_map.items()
    }
    representatives = choose_representatives(
        selected_proteins,
        sequence_lengths,
    )
    representatives = representatives.merge(
        family_linkage,
        on="family_id",
        how="left",
        validate="one_to_one",
    )

    output_root = (
        base
        / "07_MCR_candidate_neighborhoods"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    instance_dir = (
        output_root
        / "01_family_instances"
    )
    neighborhood_dir = (
        output_root
        / "02_MCR_neighborhoods"
    )
    priority_dir = (
        output_root
        / "03_candidate_prioritization"
    )
    sequence_dir = (
        output_root
        / "04_sequences"
    )
    annotation_dir = (
        output_root
        / "05_annotation_manifest"
    )

    for directory in (
        qa_dir,
        instance_dir,
        neighborhood_dir,
        priority_dir,
        sequence_dir,
        annotation_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    registry.to_csv(
        priority_dir
        / "candidate_family_registry_v01.tsv",
        sep="\t",
        index=False,
    )
    write_tsv_gz(
        instance_linkage,
        instance_dir
        / "candidate_protein_MCR_linkage_instances_v01.tsv.gz",
    )
    cluster_linkage.to_csv(
        instance_dir
        / "candidate_family_cluster_linkage_v01.tsv",
        sep="\t",
        index=False,
    )
    write_tsv_gz(
        neighborhoods,
        neighborhood_dir
        / "MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz",
    )
    locus_table.to_csv(
        neighborhood_dir
        / "target_MCR_locus_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    synteny_rows = []

    for locus_id, group in neighborhoods.groupby(
        "MCR_locus_id",
        sort=True,
    ):
        group = group.sort_values(
            "gene_start"
        )
        full_signature = [
            (
                row[
                    "MCR_gene_name"
                ]
                if row[
                    "is_MCR_gene"
                ]
                else (
                    row[
                        "family_id"
                    ]
                    if row[
                        "family_id"
                    ]
                    else "NO_FAMILY"
                )
            )
            for _, row
            in group.iterrows()
        ]
        candidate_signature = [
            row[
                "family_id"
            ]
            for _, row
            in group.iterrows()
            if row[
                "is_candidate_family"
            ]
        ]
        first = group.iloc[
            0
        ]
        synteny_rows.append(
            {
                "MCR_locus_id": (
                    locus_id
                ),
                "analysis_id": (
                    first[
                        "analysis_id"
                    ]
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
                "MCR_lineage": (
                    first[
                        "MCR_lineage"
                    ]
                ),
                "MCR_locus_type": (
                    first[
                        "MCR_locus_type"
                    ]
                ),
                "neighborhood_gene_count": len(
                    group
                ),
                "candidate_family_gene_count": int(
                    group[
                        "is_candidate_family"
                    ].map(
                        bool_value
                    ).sum()
                ),
                "ordered_family_signature": (
                    "|".join(
                        full_signature
                    )
                ),
                "ordered_candidate_signature": (
                    "|".join(
                        candidate_signature
                    )
                ),
            }
        )

    synteny = pd.DataFrame(
        synteny_rows
    )
    synteny[
        "full_signature_frequency"
    ] = synteny[
        "ordered_family_signature"
    ].map(
        synteny[
            "ordered_family_signature"
        ].value_counts()
    )
    synteny[
        "candidate_signature_frequency"
    ] = synteny[
        "ordered_candidate_signature"
    ].map(
        synteny[
            "ordered_candidate_signature"
        ].value_counts()
    )
    synteny.to_csv(
        neighborhood_dir
        / "MCR_locus_synteny_signatures_v01.tsv",
        sep="\t",
        index=False,
    )

    family_linkage.sort_values(
        [
            "priority_class",
            "linkage_class_v01",
            "minimum_fisher_q",
            "family_id",
        ],
        na_position="last",
    ).to_csv(
        priority_dir
        / "candidate_family_physical_linkage_summary_v01.tsv",
        sep="\t",
        index=False,
    )
    representatives.to_csv(
        annotation_dir
        / "candidate_family_annotation_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    all_records = []
    representative_records = []
    formal_records = []

    representative_lookup = dict(
        zip(
            representatives[
                "family_id"
            ],
            representatives[
                "representative_protein_id"
            ],
        )
    )
    registry_lookup = registry.set_index(
        "family_id"
    )

    for _, row in selected_proteins.sort_values(
        [
            "family_id",
            "protein_id",
        ]
    ).iterrows():
        family_id = row[
            "family_id"
        ]
        protein_id = row[
            "protein_id"
        ]
        priority = registry_lookup.loc[
            family_id,
            "priority_class",
        ]
        record = SeqRecord(
            Seq(
                sequence_map[
                    protein_id
                ]
            ),
            id=protein_id,
            description=(
                f"family={family_id} "
                f"cluster={row['cluster_id']} "
                f"species={row['assigned_species'] or 'Unclassified'} "
                f"priority={priority}"
            ),
        )
        all_records.append(
            record
        )

        if (
            representative_lookup[
                family_id
            ]
            == protein_id
        ):
            representative_records.append(
                SeqRecord(
                    record.seq,
                    id=(
                        f"{family_id}|{protein_id}"
                    ),
                    description=(
                        f"priority={priority} "
                        f"species={row['assigned_species'] or 'Unclassified'}"
                    ),
                )
            )

            if priority in {
                "P0_MCR_LOCUS_CONTROL",
                "P1_FORMAL_TIER1",
                "P2_FORMAL_TIER2",
            }:
                formal_records.append(
                    representative_records[
                        -1
                    ]
                )

    with gzip.open(
        sequence_dir
        / "candidate_family_all_proteins_v01.faa.gz",
        "wt",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            all_records,
            handle,
            "fasta",
        )

    with (
        sequence_dir
        / "candidate_family_representatives_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            representative_records,
            handle,
            "fasta",
        )

    with (
        sequence_dir
        / "formal_candidate_family_representatives_v01.faa"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            formal_records,
            handle,
            "fasta",
        )

    annotation_plan = """# Candidate-family functional annotation plan v01

## Primary annotation set

Annotate the representatives in:

`formal_candidate_family_representatives_v01.faa`

This set contains:

- three direct MCR-family controls;
- all unique Tier-1 families;
- all unique Tier-2 nominal phylogeny-supported families.

## Secondary annotation set

Use `candidate_family_representatives_v01.faa` only after the
formal set is complete. It also contains C452A and mcrDG-fusion
exploratory presence-pattern families.

## Recommended annotation order

1. KOfam/KEGG HMM annotation against the complete profile database.
2. Pfam/InterPro domain annotation.
3. DIAMOND search against reviewed Swiss-Prot or archaeal proteins.
4. Transmembrane-helix and signal-peptide prediction.
5. Manual inspection of families repeatedly located within 20 kb
   of MCRII loci.
6. Gene-tree reconstruction only for recurrent locus-linked
   candidates, not for all exploratory families.

A statistical association or physical linkage is not a functional
annotation. Unknown families should remain labelled as hypothetical
until supported by domain or homology evidence.
"""

    (
        annotation_dir
        / "functional_annotation_plan_v01.md"
    ).write_text(
        annotation_plan,
        encoding="utf-8",
    )

    linkage_counts = (
        family_linkage[
            "linkage_class_v01"
        ]
        .value_counts()
        .rename_axis(
            "linkage_class_v01"
        )
        .reset_index(
            name="family_count"
        )
    )
    linkage_counts.to_csv(
        priority_dir
        / "linkage_class_counts_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        *[
            (
                metric,
                value,
            )
            for metric, value
            in frozen_observed.items()
        ],
        (
            "candidate_protein_instances",
            len(
                selected_proteins
            ),
        ),
        (
            "candidate_genomes",
            selected_proteins[
                "analysis_id"
            ].nunique(),
        ),
        (
            "candidate_ANI_clusters",
            selected_proteins[
                "cluster_id"
            ].nunique(),
        ),
        (
            "coordinate_mapped_candidate_proteins",
            int(
                selected_proteins[
                    "coordinate_mapping_status"
                ].eq(
                    "MAPPED"
                ).sum()
            ),
        ),
        (
            "recovered_candidate_sequences",
            len(
                sequence_map
            ),
        ),
        (
            "combined_target_MCR_loci",
            len(
                locus_table
            ),
        ),
        (
            "McrA_only_or_non_strict_extra_loci",
            len(
                mcra_extra_loci
            ),
        ),
        (
            "MCR_neighborhood_gene_rows",
            len(
                neighborhoods
            ),
        ),
        (
            "candidate_family_representatives",
            len(
                representatives
            ),
        ),
        (
            "formal_annotation_representatives",
            len(
                formal_records
            ),
        ),
        (
            "window_bp",
            args.window_bp,
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10e_candidate_neighborhood_QA_v01.tsv",
        qa_rows,
    )

    expected_checks = {
        "all_candidate_proteins_coordinate_mapped": (
            len(
                selected_proteins
            )
            == int(
                selected_proteins[
                    "coordinate_mapping_status"
                ].eq(
                    "MAPPED"
                ).sum()
            )
        ),
        "all_candidate_sequences_recovered": (
            len(
                selected_proteins
            )
            == len(
                sequence_map
            )
        ),
        "one_representative_per_candidate_family": (
            len(
                representatives
            )
            == len(
                registry
            )
        ),
        "strict_locus_count_preserved": (
            len(
                strict_locus_table
            )
            == len(
                mcrabg
            )
        ),
        "MCR_neighborhoods_nonempty": (
            not neighborhoods.empty
        ),
        "formal_annotation_set_nonempty": (
            len(
                formal_records
            )
            > 0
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
        / "phase10e_expected_checks_v01.tsv",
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
            "Phase 10E checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10E frozen candidate counts:"
    )

    for metric, value in (
        frozen_observed.items()
    ):
        print(
            f"{metric}: {value}"
        )

    print(
        "\nPhysical-linkage classes:"
    )
    print(
        linkage_counts.to_string(
            index=False
        )
    )

    print(
        "\n[DONE] Candidate-family sequence, "
        "MCR-neighbourhood and physical-linkage "
        "audit completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
