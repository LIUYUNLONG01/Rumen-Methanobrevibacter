#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices


CLASS_ORDER = [
    "MCRI_LIKE",
    "MCRII_MrtA_LIKE",
    "MIXED_OR_UNRESOLVED",
]


def shannon_entropy(values: list[str]) -> float:
    counts = Counter(
        value
        for value in values
        if value not in {"-", "X", "?"}
    )
    total = sum(counts.values())

    if total == 0:
        return float("nan")

    return -sum(
        (count / total) * math.log2(count / total)
        for count in counts.values()
    )


def counter_text(values: list[str]) -> str:
    counts = Counter(values)
    return ";".join(
        f"{aa}:{count}"
        for aa, count in sorted(
            counts.items(),
            key=lambda item: (-item[1], item[0]),
        )
    )


def major_aa(values: list[str]) -> tuple[str, float, int]:
    usable = [
        value
        for value in values
        if value not in {"-", "X", "?"}
    ]

    if not usable:
        return "", float("nan"), 0

    counts = Counter(usable)
    aa, count = counts.most_common(1)[0]

    return aa, count / len(usable), len(usable)


def build_reference_to_target_mapping(
    reference: str,
    target: str,
) -> dict[int, int]:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load(
        "BLOSUM62"
    )
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(
        reference,
        target,
    )[0]

    coordinates = alignment.coordinates
    mapping: dict[int, int] = {}

    for index in range(
        coordinates.shape[1] - 1
    ):
        reference_start = int(
            coordinates[0, index]
        )
        reference_end = int(
            coordinates[0, index + 1]
        )
        target_start = int(
            coordinates[1, index]
        )
        target_end = int(
            coordinates[1, index + 1]
        )

        if (
            reference_end - reference_start
            == target_end - target_start
        ):
            for offset in range(
                reference_end - reference_start
            ):
                mapping[
                    reference_start + offset + 1
                ] = (
                    target_start + offset + 1
                )

    return mapping


def target_raw_to_alignment_columns(
    aligned_sequence: str,
) -> dict[int, int]:
    mapping: dict[int, int] = {}
    raw_position = 0

    for alignment_column, residue in enumerate(
        aligned_sequence,
        start=1,
    ):
        if residue != "-":
            raw_position += 1
            mapping[
                raw_position
            ] = alignment_column

    return mapping


def bool_value(value: object) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--reference-fasta",
        required=True,
    )
    parser.add_argument(
        "--reference-sites",
        required=True,
    )
    parser.add_argument(
        "--mcri-reference-haplotype",
        default="MCRA_HAP0112",
    )
    parser.add_argument(
        "--neighborhood-aa",
        type=int,
        default=10,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    phase7b = (
        analysis
        / "10_target_mcr_evolution"
    )

    alignment_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA69_aligned_v01.faa"
    )
    haplotype_summary_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA69_haplotype_summary_v01.tsv"
    )
    protein_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )
    cluster_states_path = (
        phase7b
        / "01_inputs"
        / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    )

    required_inputs = [
        alignment_path,
        haplotype_summary_path,
        protein_path,
        cluster_states_path,
        Path(args.reference_fasta),
        Path(args.reference_sites),
    ]

    for path in required_inputs:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = (
        analysis
        / "11_mcra_key_sites"
    )
    table_dir = out / "01_tables"
    figure_dir = out / "02_figures"
    itol_dir = out / "03_itol"

    for directory in (
        table_dir,
        figure_dir,
        itol_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    records = {
        record.id: str(record.seq).upper()
        for record in SeqIO.parse(
            alignment_path,
            "fasta",
        )
    }

    if len(records) != 69:
        raise SystemExit(
            f"Expected 69 aligned McrA haplotypes; "
            f"observed {len(records)}"
        )

    alignment_lengths = {
        len(sequence)
        for sequence in records.values()
    }

    if len(alignment_lengths) != 1:
        raise SystemExit(
            f"Alignment lengths differ: {alignment_lengths}"
        )

    alignment_length = next(
        iter(alignment_lengths)
    )

    haplotypes = pd.read_csv(
        haplotype_summary_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    proteins = pd.read_csv(
        protein_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    cluster_states = pd.read_csv(
        cluster_states_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(haplotypes) != 69:
        raise SystemExit(
            f"Expected 69 haplotype rows; observed {len(haplotypes)}"
        )

    if len(proteins) != 242:
        raise SystemExit(
            f"Expected 242 target McrA proteins; observed {len(proteins)}"
        )

    if len(cluster_states) != 146:
        raise SystemExit(
            f"Expected 146 target clusters; observed {len(cluster_states)}"
        )

    haplotypes = haplotypes.set_index(
        "haplotype_id",
        drop=False,
    )

    if set(records) != set(haplotypes.index):
        raise SystemExit(
            "Alignment IDs and haplotype-summary IDs differ"
        )

    reference_records = list(
        SeqIO.parse(
            args.reference_fasta,
            "fasta",
        )
    )

    if len(reference_records) != 1:
        raise SystemExit(
            "Reference FASTA must contain exactly one sequence"
        )

    reference_sequence = str(
        reference_records[0].seq
    ).upper()

    reference_sites = pd.read_csv(
        args.reference_sites,
        sep="\t",
        dtype={
            "PDB_auth_position": int,
            "reference_sequence_index": int,
        },
        keep_default_na=False,
    )

    reference_haplotype = (
        args.mcri_reference_haplotype
    )

    if reference_haplotype not in records:
        raise SystemExit(
            f"MCRI reference haplotype missing: "
            f"{reference_haplotype}"
        )

    target_aligned = records[
        reference_haplotype
    ]
    target_ungapped = target_aligned.replace(
        "-",
        "",
    )

    reference_to_target = (
        build_reference_to_target_mapping(
            reference=reference_sequence,
            target=target_ungapped,
        )
    )

    target_to_alignment = (
        target_raw_to_alignment_columns(
            target_aligned
        )
    )

    mapped_sites = []

    for _, row in reference_sites.iterrows():
        reference_index = int(
            row["reference_sequence_index"]
        )
        expected_aa = row[
            "expected_parent_aa"
        ]

        observed_reference_aa = (
            reference_sequence[
                reference_index - 1
            ]
        )

        if observed_reference_aa != expected_aa:
            raise SystemExit(
                f"Reference residue mismatch for "
                f"{row['site_code']}: expected "
                f"{expected_aa}, observed "
                f"{observed_reference_aa}"
            )

        target_position = (
            reference_to_target.get(
                reference_index
            )
        )

        if target_position is None:
            raise SystemExit(
                f"Reference site could not be mapped: "
                f"{row['site_code']}"
            )

        alignment_column = (
            target_to_alignment.get(
                target_position
            )
        )

        if alignment_column is None:
            raise SystemExit(
                f"Target raw position not found in "
                f"alignment: {target_position}"
            )

        target_aa = target_ungapped[
            target_position - 1
        ]

        if target_aa != expected_aa:
            raise SystemExit(
                f"Mapped M. olleyae residue mismatch for "
                f"{row['site_code']}: expected "
                f"{expected_aa}, observed {target_aa}"
            )

        mapped_sites.append(
            {
                **row.to_dict(),
                "reference_haplotype": (
                    reference_haplotype
                ),
                "reference_haplotype_raw_position": (
                    target_position
                ),
                "alignment_column": alignment_column,
                "reference_haplotype_residue": (
                    target_aa
                ),
            }
        )

    mapped_sites_df = pd.DataFrame(
        mapped_sites
    )

    mapped_sites_df.to_csv(
        table_dir
        / "McrA_reference_PTM_site_mapping_v01.tsv",
        sep="\t",
        index=False,
    )

    class_members = {
        class_name: [
            haplotype_id
            for haplotype_id in records
            if (
                haplotypes.loc[
                    haplotype_id,
                    "paralog_class",
                ]
                == class_name
            )
        ]
        for class_name in CLASS_ORDER
    }

    if len(class_members["MCRI_LIKE"]) != 49:
        raise SystemExit(
            "Expected 49 MCRI-like haplotypes"
        )

    if len(
        class_members["MCRII_MrtA_LIKE"]
    ) != 14:
        raise SystemExit(
            "Expected 14 MCRII/MrtA-like haplotypes"
        )

    alignment_rows = []
    fixed_rows = []
    diagnostic_rows = []

    ptm_columns = {
        int(row["alignment_column"]): row[
            "site_code"
        ]
        for _, row in mapped_sites_df.iterrows()
    }

    for column in range(
        1,
        alignment_length + 1,
    ):
        all_values = [
            sequence[column - 1]
            for sequence in records.values()
        ]

        row = {
            "alignment_column": column,
            "all_haplotype_counts": counter_text(
                all_values
            ),
            "all_haplotype_entropy_bits": (
                shannon_entropy(all_values)
            ),
            "all_gap_fraction": (
                sum(value == "-" for value in all_values)
                / len(all_values)
            ),
            "is_reference_PTM_site": (
                column in ptm_columns
            ),
            "reference_PTM_site_code": (
                ptm_columns.get(column, "")
            ),
        }

        class_major = {}

        for class_name in CLASS_ORDER:
            values = [
                records[haplotype_id][
                    column - 1
                ]
                for haplotype_id in class_members[
                    class_name
                ]
            ]

            major, frequency, usable = major_aa(
                values
            )

            row[
                f"{class_name}_counts"
            ] = counter_text(values)
            row[
                f"{class_name}_major_aa"
            ] = major
            row[
                f"{class_name}_major_frequency"
            ] = frequency
            row[
                f"{class_name}_usable_haplotypes"
            ] = usable
            row[
                f"{class_name}_entropy_bits"
            ] = shannon_entropy(values)

            class_major[class_name] = (
                major,
                frequency,
                usable,
                len(
                    {
                        value
                        for value in values
                        if value not in {
                            "-",
                            "X",
                            "?",
                        }
                    }
                ),
            )

        mcri = class_major["MCRI_LIKE"]
        mcrii = class_major[
            "MCRII_MrtA_LIKE"
        ]

        fixed_difference = (
            mcri[2] == 49
            and mcrii[2] == 14
            and mcri[3] == 1
            and mcrii[3] == 1
            and mcri[0] != mcrii[0]
        )

        diagnostic_90 = (
            mcri[0]
            and mcrii[0]
            and mcri[0] != mcrii[0]
            and mcri[1] >= 0.90
            and mcrii[1] >= 0.90
        )

        row[
            "MCRI_MCRII_fixed_difference"
        ] = fixed_difference
        row[
            "MCRI_MCRII_diagnostic_90"
        ] = diagnostic_90

        alignment_rows.append(row)

        nearest_ptm = None
        nearest_distance = None

        if mapped_sites:
            nearest = min(
                mapped_sites,
                key=lambda item: abs(
                    int(
                        item[
                            "alignment_column"
                        ]
                    )
                    - column
                ),
            )
            nearest_ptm = nearest[
                "site_code"
            ]
            nearest_distance = abs(
                int(
                    nearest[
                        "alignment_column"
                    ]
                )
                - column
            )

        if fixed_difference:
            fixed_rows.append(
                {
                    "alignment_column": column,
                    "MCRI_fixed_aa": mcri[0],
                    "MCRII_fixed_aa": mcrii[0],
                    "nearest_PTM_site": (
                        nearest_ptm
                    ),
                    "distance_to_nearest_PTM_alignment_columns": (
                        nearest_distance
                    ),
                    "within_5_columns_of_PTM": (
                        nearest_distance is not None
                        and nearest_distance <= 5
                    ),
                    "within_10_columns_of_PTM": (
                        nearest_distance is not None
                        and nearest_distance <= 10
                    ),
                }
            )

        if diagnostic_90:
            diagnostic_rows.append(
                {
                    "alignment_column": column,
                    "MCRI_major_aa": mcri[0],
                    "MCRI_major_frequency": mcri[1],
                    "MCRII_major_aa": mcrii[0],
                    "MCRII_major_frequency": (
                        mcrii[1]
                    ),
                    "is_fixed_difference": (
                        fixed_difference
                    ),
                    "nearest_PTM_site": (
                        nearest_ptm
                    ),
                    "distance_to_nearest_PTM_alignment_columns": (
                        nearest_distance
                    ),
                }
            )

    alignment_stats = pd.DataFrame(
        alignment_rows
    )
    fixed = pd.DataFrame(fixed_rows)
    diagnostic = pd.DataFrame(
        diagnostic_rows
    )

    alignment_stats.to_csv(
        table_dir
        / "McrA69_alignment_column_statistics_v01.tsv",
        sep="\t",
        index=False,
    )
    fixed.to_csv(
        table_dir
        / "McrA69_MCRI_MCRII_fixed_differences_v01.tsv",
        sep="\t",
        index=False,
    )
    diagnostic.to_csv(
        table_dir
        / "McrA69_MCRI_MCRII_diagnostic_sites_v01.tsv",
        sep="\t",
        index=False,
    )

    ptm_rows = []
    ptm_variant_haplotypes = []

    for _, site in mapped_sites_df.iterrows():
        column = int(
            site["alignment_column"]
        )
        expected = site[
            "expected_parent_aa"
        ]

        all_values = {
            haplotype_id: records[
                haplotype_id
            ][column - 1]
            for haplotype_id in records
        }

        row = {
            **site.to_dict(),
            "all_haplotype_counts": counter_text(
                list(all_values.values())
            ),
            "all_haplotypes_expected_parent_aa": (
                sum(
                    value == expected
                    for value in all_values.values()
                )
            ),
            "all_haplotypes_variant": (
                sum(
                    value != expected
                    for value in all_values.values()
                )
            ),
        }

        for class_name in CLASS_ORDER:
            class_values = [
                all_values[haplotype_id]
                for haplotype_id in class_members[
                    class_name
                ]
            ]

            row[
                f"{class_name}_counts"
            ] = counter_text(
                class_values
            )
            row[
                f"{class_name}_variant_haplotypes"
            ] = sum(
                value != expected
                for value in class_values
            )

        ptm_rows.append(row)

        for haplotype_id, residue in (
            all_values.items()
        ):
            if residue != expected:
                ptm_variant_haplotypes.append(
                    {
                        "site_code": site[
                            "site_code"
                        ],
                        "modification": site[
                            "modification"
                        ],
                        "PDB_auth_position": site[
                            "PDB_auth_position"
                        ],
                        "alignment_column": column,
                        "expected_parent_aa": (
                            expected
                        ),
                        "variant_aa": residue,
                        "haplotype_id": (
                            haplotype_id
                        ),
                        "paralog_class": (
                            haplotypes.loc[
                                haplotype_id,
                                "paralog_class",
                            ]
                        ),
                        "GTDB_species": (
                            haplotypes.loc[
                                haplotype_id,
                                "GTDB_species",
                            ]
                        ),
                        "ANI99_clusters": (
                            haplotypes.loc[
                                haplotype_id,
                                "ANI99_clusters",
                            ]
                        ),
                        "data_sources": (
                            haplotypes.loc[
                                haplotype_id,
                                "data_sources",
                            ]
                        ),
                    }
                )

    ptm_conservation = pd.DataFrame(
        ptm_rows
    )
    ptm_variants = pd.DataFrame(
        ptm_variant_haplotypes
    )

    ptm_conservation.to_csv(
        table_dir
        / "McrA69_PTM_site_conservation_v01.tsv",
        sep="\t",
        index=False,
    )
    ptm_variants.to_csv(
        table_dir
        / "McrA69_PTM_site_variant_haplotypes_v01.tsv",
        sep="\t",
        index=False,
    )

    if not ptm_variants.empty:
        protein_ptm_variants = (
            proteins.merge(
                ptm_variants[
                    [
                        "site_code",
                        "PDB_auth_position",
                        "alignment_column",
                        "expected_parent_aa",
                        "variant_aa",
                        "haplotype_id",
                    ]
                ],
                on="haplotype_id",
                how="inner",
                validate="many_to_many",
            )
        )
    else:
        protein_ptm_variants = (
            proteins.iloc[0:0].copy()
        )

    protein_ptm_variants.to_csv(
        table_dir
        / "McrA242_PTM_variant_proteins_v01.tsv",
        sep="\t",
        index=False,
    )

    neighborhood_rows = []

    for _, site in mapped_sites_df.iterrows():
        site_column = int(
            site["alignment_column"]
        )

        for column in range(
            max(
                1,
                site_column
                - args.neighborhood_aa,
            ),
            min(
                alignment_length,
                site_column
                + args.neighborhood_aa,
            )
            + 1,
        ):
            stats_row = alignment_stats.loc[
                alignment_stats[
                    "alignment_column"
                ].eq(column)
            ].iloc[0]

            neighborhood_rows.append(
                {
                    "site_code": site[
                        "site_code"
                    ],
                    "PDB_auth_position": site[
                        "PDB_auth_position"
                    ],
                    "site_alignment_column": (
                        site_column
                    ),
                    "alignment_column": column,
                    "relative_alignment_offset": (
                        column - site_column
                    ),
                    "all_haplotype_counts": (
                        stats_row[
                            "all_haplotype_counts"
                        ]
                    ),
                    "all_haplotype_entropy_bits": (
                        stats_row[
                            "all_haplotype_entropy_bits"
                        ]
                    ),
                    "MCRI_major_aa": (
                        stats_row[
                            "MCRI_LIKE_major_aa"
                        ]
                    ),
                    "MCRI_major_frequency": (
                        stats_row[
                            "MCRI_LIKE_major_frequency"
                        ]
                    ),
                    "MCRII_major_aa": (
                        stats_row[
                            "MCRII_MrtA_LIKE_major_aa"
                        ]
                    ),
                    "MCRII_major_frequency": (
                        stats_row[
                            "MCRII_MrtA_LIKE_major_frequency"
                        ]
                    ),
                    "fixed_MCRI_MCRII_difference": (
                        stats_row[
                            "MCRI_MCRII_fixed_difference"
                        ]
                    ),
                    "diagnostic_90": (
                        stats_row[
                            "MCRI_MCRII_diagnostic_90"
                        ]
                    ),
                }
            )

    neighborhood = pd.DataFrame(
        neighborhood_rows
    )
    neighborhood.to_csv(
        table_dir
        / "McrA69_PTM_neighborhood_variation_v01.tsv",
        sep="\t",
        index=False,
    )

    candidate_rows = []

    for _, row in ptm_variants.iterrows():
        candidate_rows.append(
            {
                "candidate_type": (
                    "PTM_PARENT_RESIDUE_SUBSTITUTION"
                ),
                "priority_score": 100,
                "site_or_alignment_column": (
                    row["site_code"]
                ),
                "alignment_column": (
                    row["alignment_column"]
                ),
                "MCRI_aa": "",
                "MCRII_aa": "",
                "variant_haplotype": (
                    row["haplotype_id"]
                ),
                "variant_aa": row[
                    "variant_aa"
                ],
                "nearest_PTM_site": (
                    row["site_code"]
                ),
                "distance_to_PTM": 0,
                "interpretation": (
                    "Direct replacement of the "
                    "canonical parent residue at a "
                    "known active-site PTM position"
                ),
            }
        )

    for _, row in fixed.iterrows():
        distance = int(
            row[
                "distance_to_nearest_PTM_alignment_columns"
            ]
        )

        if distance <= 5:
            score = 80 - distance
            category = (
                "LINEAGE_FIXED_WITHIN_5_OF_PTM"
            )
        elif distance <= 10:
            score = 60 - distance
            category = (
                "LINEAGE_FIXED_WITHIN_10_OF_PTM"
            )
        else:
            score = 30
            category = (
                "LINEAGE_FIXED_DISTAL"
            )

        candidate_rows.append(
            {
                "candidate_type": category,
                "priority_score": score,
                "site_or_alignment_column": (
                    row[
                        "alignment_column"
                    ]
                ),
                "alignment_column": (
                    row[
                        "alignment_column"
                    ]
                ),
                "MCRI_aa": row[
                    "MCRI_fixed_aa"
                ],
                "MCRII_aa": row[
                    "MCRII_fixed_aa"
                ],
                "variant_haplotype": "",
                "variant_aa": "",
                "nearest_PTM_site": (
                    row[
                        "nearest_PTM_site"
                    ]
                ),
                "distance_to_PTM": distance,
                "interpretation": (
                    "Fixed amino-acid difference "
                    "between MCRI-like and "
                    "MCRII/MrtA-like haplotypes"
                ),
            }
        )

    candidates = pd.DataFrame(
        candidate_rows
    ).sort_values(
        [
            "priority_score",
            "alignment_column",
        ],
        ascending=[
            False,
            True,
        ],
    )

    candidates.to_csv(
        table_dir
        / "McrA_candidate_functional_variants_ranked_v01.tsv",
        sep="\t",
        index=False,
    )

    variant_haplotype_ids = set(
        ptm_variants[
            "haplotype_id"
        ]
    ) if not ptm_variants.empty else set()

    cluster_priority_rows = []

    for _, cluster in cluster_states.iterrows():
        cluster_haplotypes = {
            value
            for column in (
                "primary_MCRI_McrA_haplotype",
                "primary_MCRII_McrA_haplotype",
            )
            for value in [
                cluster.get(column, "")
            ]
            if value
        }

        has_ptm_variant = bool(
            cluster_haplotypes
            & variant_haplotype_ids
        )

        has_mcrii = bool_value(
            cluster[
                "has_MCRII_MrtA_like_McrA"
            ]
        )
        has_mcri = bool_value(
            cluster[
                "has_MCRI_like_McrA"
            ]
        )
        fusion = bool_value(
            cluster["has_mcrDG_fusion"]
        )

        quality = cluster[
            "genome_representative_quality_tier"
        ]

        score = 0
        reasons = []

        if has_ptm_variant:
            score += 100
            reasons.append(
                "canonical_PTM_parent_substitution"
            )

        if fusion:
            score += 50
            reasons.append("mcrDG_fusion")

        if has_mcri and has_mcrii:
            score += 40
            reasons.append("dual_MCRI_MCRII")

        elif has_mcrii:
            score += 30
            reasons.append("MCRII_only")

        if quality == "HQ_ANALYSIS_90_5":
            score += 20
            reasons.append("HQ_genome_rep")
        elif quality == "MQ_ANALYSIS_70_10":
            score += 10
            reasons.append("MQ_genome_rep")

        if cluster[
            "MCR_context_role"
        ] == "STRICT_MCRABG_CONTEXT":
            score += 10
            reasons.append(
                "strict_McrABG_context"
            )

        cluster_priority_rows.append(
            {
                "cluster_id": cluster[
                    "cluster_id"
                ],
                "GTDB_species": cluster[
                    "GTDB_species"
                ],
                "cluster_size": cluster[
                    "cluster_size"
                ],
                "MCR_state": cluster[
                    "MCR_state_v01"
                ],
                "has_mcrDG_fusion": fusion,
                "has_canonical_PTM_parent_substitution": (
                    has_ptm_variant
                ),
                "PTM_variant_haplotypes": ";".join(
                    sorted(
                        cluster_haplotypes
                        & variant_haplotype_ids
                    )
                ),
                "genome_representative_quality_tier": (
                    quality
                ),
                "genome_representative_analysis_id": (
                    cluster[
                        "genome_representative_analysis_id"
                    ]
                ),
                "MCR_context_representative_analysis_id": (
                    cluster[
                        "MCR_context_representative_analysis_id"
                    ]
                ),
                "priority_score": score,
                "priority_reasons": ";".join(
                    reasons
                ),
            }
        )

    cluster_priority = pd.DataFrame(
        cluster_priority_rows
    ).sort_values(
        [
            "priority_score",
            "cluster_size",
        ],
        ascending=[
            False,
            False,
        ],
    )

    cluster_priority.to_csv(
        table_dir
        / "Methanobrevibacter_experimental_priority_clusters_v01.tsv",
        sep="\t",
        index=False,
    )

    # iTOL binary annotation for PTM variants on the McrA gene tree.
    with (
        itol_dir
        / "itol_McrA69_PTM_parent_variants_v01.txt"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write("DATASET_BINARY\n")
        handle.write("SEPARATOR TAB\n")
        handle.write(
            "DATASET_LABEL\tPTM parent-residue variants\n"
        )
        handle.write("COLOR\t#000000\n")
        handle.write(
            "FIELD_LABELS\t"
            + "\t".join(
                mapped_sites_df[
                    "site_code"
                ]
            )
            + "\n"
        )
        handle.write(
            "FIELD_COLORS\t"
            + "\t".join(
                [
                    "#7F3C8D",
                    "#11A579",
                    "#3969AC",
                    "#F2B701",
                    "#E73F74",
                    "#80BA5A",
                ][: len(mapped_sites_df)]
            )
            + "\n"
        )
        handle.write("DATA\n")

        for haplotype_id in sorted(records):
            values = []

            for _, site in mapped_sites_df.iterrows():
                residue = records[
                    haplotype_id
                ][
                    int(
                        site[
                            "alignment_column"
                        ]
                    )
                    - 1
                ]
                values.append(
                    "1"
                    if residue
                    != site[
                        "expected_parent_aa"
                    ]
                    else "-1"
                )

            handle.write(
                haplotype_id
                + "\t"
                + "\t".join(values)
                + "\n"
            )

    # Figures
    try:
        import matplotlib.pyplot as plt

        x = alignment_stats[
            "alignment_column"
        ].astype(int).to_numpy()
        entropy = alignment_stats[
            "all_haplotype_entropy_bits"
        ].astype(float).to_numpy()
        fixed_mask = alignment_stats[
            "MCRI_MCRII_fixed_difference"
        ].astype(bool).to_numpy()

        fig, ax = plt.subplots(
            figsize=(11, 4.5)
        )
        ax.plot(
            x,
            entropy,
            linewidth=0.8,
        )
        ax.scatter(
            x[fixed_mask],
            entropy[fixed_mask],
            s=10,
            label="MCRI–MCRII fixed difference",
        )

        for _, site in mapped_sites_df.iterrows():
            column = int(
                site["alignment_column"]
            )
            ax.axvline(
                column,
                linewidth=0.8,
                linestyle="--",
            )
            ax.text(
                column,
                ax.get_ylim()[1] * 0.95,
                site["site_code"],
                rotation=90,
                va="top",
                ha="right",
                fontsize=7,
            )

        ax.set_xlabel(
            "McrA alignment column"
        )
        ax.set_ylabel(
            "Shannon entropy (bits)"
        )
        ax.set_title(
            "Methanobrevibacter McrA sequence variation "
            "and active-site PTM positions"
        )
        ax.legend(
            frameon=False,
            fontsize=8,
        )
        fig.tight_layout()
        fig.savefig(
            figure_dir
            / "McrA_variation_landscape_v01.pdf",
            bbox_inches="tight",
        )
        fig.savefig(
            figure_dir
            / "McrA_variation_landscape_v01.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

        ptm_matrix = []
        row_labels = []

        for haplotype_id in sorted(
            records,
            key=lambda item: (
                CLASS_ORDER.index(
                    haplotypes.loc[
                        item,
                        "paralog_class",
                    ]
                )
                if haplotypes.loc[
                    item,
                    "paralog_class",
                ] in CLASS_ORDER
                else len(CLASS_ORDER),
                item,
            ),
        ):
            row_labels.append(
                haplotype_id
            )
            ptm_matrix.append(
                [
                    0
                    if records[
                        haplotype_id
                    ][
                        int(
                            site[
                                "alignment_column"
                            ]
                        )
                        - 1
                    ]
                    == site[
                        "expected_parent_aa"
                    ]
                    else 1
                    for _, site in (
                        mapped_sites_df.iterrows()
                    )
                ]
            )

        matrix = np.asarray(
            ptm_matrix,
            dtype=float,
        )

        fig, ax = plt.subplots(
            figsize=(7, 10)
        )
        image = ax.imshow(
            matrix,
            aspect="auto",
            interpolation="nearest",
            vmin=0,
            vmax=1,
        )
        ax.set_xticks(
            range(len(mapped_sites_df))
        )
        ax.set_xticklabels(
            mapped_sites_df["site_code"],
            rotation=45,
            ha="right",
        )
        ax.set_yticks(
            range(len(row_labels))
        )
        ax.set_yticklabels(
            row_labels,
            fontsize=5,
        )
        ax.set_title(
            "Canonical McrA PTM parent-residue substitutions"
        )
        fig.colorbar(
            image,
            ax=ax,
            label="0 = canonical; 1 = substituted",
            fraction=0.025,
            pad=0.02,
        )
        fig.tight_layout()
        fig.savefig(
            figure_dir
            / "McrA_PTM_parent_residue_matrix_v01.pdf",
            bbox_inches="tight",
        )
        fig.savefig(
            figure_dir
            / "McrA_PTM_parent_residue_matrix_v01.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

    except Exception as exc:
        (
            figure_dir
            / "FIGURE_GENERATION_WARNING_v01.txt"
        ).write_text(
            str(exc),
            encoding="utf-8",
        )

    summary = [
        ("aligned_McrA_haplotypes", len(records)),
        (
            "alignment_length_aa",
            alignment_length,
        ),
        (
            "MCRI_like_haplotypes",
            len(class_members["MCRI_LIKE"]),
        ),
        (
            "MCRII_MrtA_like_haplotypes",
            len(
                class_members[
                    "MCRII_MrtA_LIKE"
                ]
            ),
        ),
        (
            "mixed_or_unresolved_haplotypes",
            len(
                class_members[
                    "MIXED_OR_UNRESOLVED"
                ]
            ),
        ),
        (
            "mapped_reference_PTM_sites",
            len(mapped_sites_df),
        ),
        (
            "PTM_sites_fully_conserved_across_69_haplotypes",
            int(
                ptm_conservation[
                    "all_haplotypes_variant"
                ].astype(int).eq(0).sum()
            ),
        ),
        (
            "PTM_sites_with_parent_residue_substitution",
            int(
                ptm_conservation[
                    "all_haplotypes_variant"
                ].astype(int).gt(0).sum()
            ),
        ),
        (
            "PTM_variant_haplotypes",
            len(ptm_variants),
        ),
        (
            "PTM_variant_proteins",
            len(protein_ptm_variants),
        ),
        (
            "MCRI_MCRII_fixed_difference_sites",
            len(fixed),
        ),
        (
            "MCRI_MCRII_diagnostic_90_sites",
            len(diagnostic),
        ),
        (
            "fixed_difference_sites_within_5_columns_of_PTM",
            int(
                fixed[
                    "within_5_columns_of_PTM"
                ].astype(bool).sum()
            ),
        ),
        (
            "fixed_difference_sites_within_10_columns_of_PTM",
            int(
                fixed[
                    "within_10_columns_of_PTM"
                ].astype(bool).sum()
            ),
        ),
        (
            "experimental_priority_clusters_score_ge_80",
            int(
                cluster_priority[
                    "priority_score"
                ].astype(int).ge(80).sum()
            ),
        ),
    ]

    with (
        table_dir
        / "phase8a_McrA_key_site_QA_summary_v01.tsv"
    ).open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(["metric", "value"])
        writer.writerows(summary)

    for key, value in summary:
        print(f"{key}: {value}")

    print("\nPTM-site conservation:")
    print(
        ptm_conservation[
            [
                "site_code",
                "PDB_auth_position",
                "alignment_column",
                "expected_parent_aa",
                "all_haplotype_counts",
                "all_haplotypes_variant",
            ]
        ].to_string(index=False)
    )

    if not ptm_variants.empty:
        print("\nCanonical PTM parent-residue substitutions:")
        print(
            ptm_variants.to_string(
                index=False
            )
        )

    print(
        "\n[DONE] Phase 8A McrA key-site analysis completed."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
