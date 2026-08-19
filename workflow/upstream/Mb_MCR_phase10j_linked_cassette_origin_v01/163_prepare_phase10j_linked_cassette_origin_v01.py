#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


CASSETTE_FAMILIES = {
    "OG0000155": {
        "short_name": "VhcD_like",
        "annotation": (
            "K14127 F420-non-reducing hydrogenase "
            "iron-sulfur subunit (VhcD/FlpD-like)"
        ),
    },
    "OG0000234": {
        "short_name": "FdhB",
        "annotation": (
            "K00125 F420-dependent formate "
            "dehydrogenase beta subunit"
        ),
    },
    "OG0001650": {
        "short_name": "Molybdop_Fe4S4",
        "annotation": (
            "PF04879 molybdopterin oxidoreductase "
            "Fe4S4-domain protein"
        ),
    },
    "OG0002535": {
        "short_name": "HypA_linked",
        "annotation": (
            "K04651 linked HypA-like nickel "
            "incorporation protein"
        ),
    },
}

TRIPLE_TRANSCRIPTION_ORDER = [
    "OG0001650",
    "OG0000234",
    "OG0000155",
]

EXPECTED = {
    "linked_clusters": 8,
    "linked_cassette_families": 4,
    "linked_family_instances_per_family": 8,
    "OG0000155_cluster_prevalence": 117,
    "OG0000234_cluster_prevalence": 115,
    "OG0001650_cluster_prevalence": 40,
    "OG0002535_cluster_prevalence": 8,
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


def parse_attributes(
    text: str,
) -> dict[str, str]:
    output = {}

    for field in text.split(
        ";"
    ):
        field = field.strip()

        if (
            field
            and "=" in field
        ):
            key, value = field.split(
                "=",
                1,
            )
            output[
                key.strip()
            ] = value.strip()

    return output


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
                or line.startswith(
                    "#"
                )
            ):
                continue

            fields = line.rstrip(
                "\n"
            ).split(
                "\t"
            )

            if (
                len(
                    fields
                )
                < 9
                or fields[
                    2
                ]
                != "CDS"
            ):
                continue

            attributes = parse_attributes(
                fields[
                    8
                ]
            )
            identifier = next(
                (
                    attributes.get(
                        key,
                        ""
                    )
                    for key in (
                        "ID",
                        "protein_id",
                        "Name",
                        "Parent",
                    )
                    if attributes.get(
                        key,
                        ""
                    )
                ),
                "",
            )
            rows.append(
                {
                    "analysis_id": (
                        analysis_id
                    ),
                    "contig_id": (
                        fields[
                            0
                        ]
                    ),
                    "gene_start": int(
                        fields[
                            3
                        ]
                    ),
                    "gene_end": int(
                        fields[
                            4
                        ]
                    ),
                    "gene_strand": (
                        fields[
                            6
                        ]
                    ),
                    "gff_identifier": (
                        identifier
                    ),
                }
            )

    table = pd.DataFrame(
        rows
    )

    if table.empty:
        raise RuntimeError(
            f"No CDS features in {path}"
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


def protein_ordinal(
    protein_id: str,
) -> int | None:
    match = re.search(
        r"_(\d+)$",
        str(
            protein_id
        ),
    )

    return (
        int(
            match.group(
                1
            )
        )
        if match
        else None
    )


def map_proteins_to_gff(
    gff: pd.DataFrame,
    protein_ids: list[str],
) -> pd.DataFrame:
    exact = {
        identifier: index
        for index, identifier
        in enumerate(
            gff[
                "gff_identifier"
            ]
        )
        if identifier
    }
    rows = []

    for protein_id in protein_ids:
        row_index = exact.get(
            protein_id
        )
        method = (
            "GFF_ATTRIBUTE_EXACT"
        )

        if row_index is None:
            contig_id = str(
                protein_id
            ).rsplit(
                "_",
                1,
            )[
                0
            ]
            ordinal = protein_ordinal(
                protein_id
            )

            if ordinal is not None:
                candidate = gff[
                    gff[
                        "contig_id"
                    ].eq(
                        contig_id
                    )
                    & gff[
                        "contig_CDS_ordinal"
                    ].eq(
                        ordinal
                    )
                ]

                if len(
                    candidate
                ) == 1:
                    row_index = int(
                        candidate.index[
                            0
                        ]
                    )
                    method = (
                        "CONTIG_ORDINAL_FALLBACK"
                    )

        if row_index is None:
            rows.append(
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

        row = gff.loc[
            row_index
        ]
        rows.append(
            {
                "protein_id": (
                    protein_id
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
                "coordinate_mapping_status": (
                    "MAPPED"
                ),
                "coordinate_mapping_method": (
                    method
                ),
            }
        )

    return pd.DataFrame(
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


def interval_distance(
    first_start: int,
    first_end: int,
    second_start: int,
    second_end: int,
) -> int:
    if first_end < second_start:
        return (
            second_start
            - first_end
            - 1
        )

    if second_end < first_start:
        return (
            first_start
            - second_end
            - 1
        )

    return 0


def transcription_order(
    group: pd.DataFrame,
    strand: str,
) -> list[str]:
    ordered = group.sort_values(
        "gene_start",
        ascending=(
            strand
            == "+"
        ),
    )

    return ordered[
        "family_id"
    ].tolist()


def detect_electron_transfer_triples(
    instances: pd.DataFrame,
    maximum_span_bp: int = 6000,
    maximum_ordinal_gap: int = 2,
) -> pd.DataFrame:
    rows = []

    for (
        analysis_id,
        contig_id,
    ), contig in instances.groupby(
        [
            "analysis_id",
            "contig_id",
        ],
        sort=True,
    ):
        family_groups = {
            family_id: contig[
                contig[
                    "family_id"
                ].eq(
                    family_id
                )
            ]
            for family_id in (
                TRIPLE_TRANSCRIPTION_ORDER
            )
        }

        if any(
            group.empty
            for group in (
                family_groups.values()
            )
        ):
            continue

        combinations = itertools.product(
            *[
                list(
                    group.index
                )
                for group in family_groups.values()
            ]
        )

        for indices in combinations:
            current = contig.loc[
                list(
                    indices
                )
            ].copy()

            if current[
                "gene_strand"
            ].nunique() != 1:
                continue

            strand = current[
                "gene_strand"
            ].iloc[
                0
            ]

            if transcription_order(
                current,
                strand,
            ) != TRIPLE_TRANSCRIPTION_ORDER:
                continue

            span = (
                int(
                    current[
                        "gene_end"
                    ].max()
                )
                - int(
                    current[
                        "gene_start"
                    ].min()
                )
                + 1
            )

            if span > maximum_span_bp:
                continue

            ordinal = current.sort_values(
                "gene_start",
                ascending=(
                    strand
                    == "+"
                ),
            )[
                "contig_CDS_ordinal"
            ].to_numpy(
                dtype=int
            )
            gaps = np.abs(
                np.diff(
                    ordinal
                )
            )

            if (
                len(
                    gaps
                )
                and gaps.max()
                > maximum_ordinal_gap
            ):
                continue

            family_map = current.set_index(
                "family_id"
            )
            rows.append(
                {
                    "analysis_id": (
                        analysis_id
                    ),
                    "contig_id": (
                        contig_id
                    ),
                    "triple_strand": (
                        strand
                    ),
                    "triple_start": int(
                        current[
                            "gene_start"
                        ].min()
                    ),
                    "triple_end": int(
                        current[
                            "gene_end"
                        ].max()
                    ),
                    "triple_span_bp": (
                        span
                    ),
                    "maximum_CDS_ordinal_gap": (
                        int(
                            gaps.max()
                        )
                        if len(
                            gaps
                        )
                        else 0
                    ),
                    "OG0001650_protein_id": (
                        family_map.loc[
                            "OG0001650",
                            "protein_id",
                        ]
                    ),
                    "OG0000234_protein_id": (
                        family_map.loc[
                            "OG0000234",
                            "protein_id",
                        ]
                    ),
                    "OG0000155_protein_id": (
                        family_map.loc[
                            "OG0000155",
                            "protein_id",
                        ]
                    ),
                }
            )

    output = pd.DataFrame(
        rows
    )

    if output.empty:
        return output

    output = (
        output.sort_values(
            [
                "analysis_id",
                "contig_id",
                "triple_span_bp",
                "maximum_CDS_ordinal_gap",
            ]
        )
        .drop_duplicates(
            subset=[
                "analysis_id",
                "contig_id",
                "OG0001650_protein_id",
                "OG0000234_protein_id",
                "OG0000155_protein_id",
            ]
        )
        .reset_index(
            drop=True
        )
    )

    return output


def attach_hypa_to_triples(
    triples: pd.DataFrame,
    instances: pd.DataFrame,
    linked_hypa_instances: pd.DataFrame,
    maximum_distance_bp: int = 5000,
) -> pd.DataFrame:
    if triples.empty:
        return triples

    linked_hypa_ids = set(
        linked_hypa_instances[
            "protein_id"
        ]
    )
    rows = []

    for _, triple in triples.iterrows():
        hypa = instances[
            instances[
                "analysis_id"
            ].eq(
                triple[
                    "analysis_id"
                ]
            )
            & instances[
                "contig_id"
            ].eq(
                triple[
                    "contig_id"
                ]
            )
            & instances[
                "family_id"
            ].eq(
                "OG0002535"
            )
        ].copy()

        best = None

        for _, current in hypa.iterrows():
            distance = interval_distance(
                int(
                    triple[
                        "triple_start"
                    ]
                ),
                int(
                    triple[
                        "triple_end"
                    ]
                ),
                int(
                    current[
                        "gene_start"
                    ]
                ),
                int(
                    current[
                        "gene_end"
                    ]
                ),
            )

            if (
                distance
                > maximum_distance_bp
                or current[
                    "gene_strand"
                ]
                == triple[
                    "triple_strand"
                ]
            ):
                continue

            candidate = {
                "protein_id": (
                    current[
                        "protein_id"
                    ]
                ),
                "distance_bp": (
                    distance
                ),
                "gene_start": int(
                    current[
                        "gene_start"
                    ]
                ),
                "gene_end": int(
                    current[
                        "gene_end"
                    ]
                ),
                "gene_strand": (
                    current[
                        "gene_strand"
                    ]
                ),
            }

            if (
                best is None
                or candidate[
                    "distance_bp"
                ]
                < best[
                    "distance_bp"
                ]
            ):
                best = candidate

        row = triple.to_dict()

        if best is None:
            row.update(
                {
                    "OG0002535_protein_id": (
                        ""
                    ),
                    "HypA_opposite_strand": (
                        False
                    ),
                    "triple_to_HypA_distance_bp": (
                        np.nan
                    ),
                    "quadruple_cassette_present": (
                        False
                    ),
                    "MCRII_linked_cassette": (
                        False
                    ),
                }
            )
        else:
            row.update(
                {
                    "OG0002535_protein_id": (
                        best[
                            "protein_id"
                        ]
                    ),
                    "HypA_opposite_strand": (
                        True
                    ),
                    "triple_to_HypA_distance_bp": (
                        best[
                            "distance_bp"
                        ]
                    ),
                    "quadruple_cassette_present": (
                        True
                    ),
                    "MCRII_linked_cassette": (
                        best[
                            "protein_id"
                        ]
                        in linked_hypa_ids
                    ),
                }
            )

        rows.append(
            row
        )

    return pd.DataFrame(
        rows
    )


def choose_cluster_representatives(
    instances: pd.DataFrame,
    linked_instance_map: dict[
        tuple[
            str,
            str,
        ],
        str,
    ],
) -> pd.DataFrame:
    rows = []

    for (
        family_id,
        cluster_id,
    ), group in instances.groupby(
        [
            "family_id",
            "cluster_id",
        ],
        sort=True,
    ):
        forced = linked_instance_map.get(
            (
                family_id,
                cluster_id,
            )
        )

        if forced:
            selected = group[
                group[
                    "protein_id"
                ].eq(
                    forced
                )
            ]

            if len(
                selected
            ) != 1:
                raise RuntimeError(
                    f"Forced linked protein {forced} "
                    f"was not uniquely found"
                )

            row = selected.iloc[
                0
            ].copy()
            row[
                "selection_method"
            ] = (
                "FORCED_LINKED_LOCUS_COPY"
            )
            rows.append(
                row
            )
            continue

        group = group.copy()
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
            "context_score"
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
                "quality_score",
                "context_score",
                "genome_rep_score",
                "completeness_numeric",
                "contamination_numeric",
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
                True,
            ],
        )
        row = group.iloc[
            0
        ].copy()
        row[
            "selection_method"
        ] = (
            "BEST_QUALITY_CLUSTER_COPY"
        )
        rows.append(
            row
        )

    return pd.DataFrame(
        rows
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
        / "12_linked_cassette_origin"
    )
    qa_dir = (
        output_root
        / "00_QA"
    )
    input_dir = (
        output_root
        / "01_inputs"
    )
    context_dir = (
        output_root
        / "02_global_context"
    )
    phylo_dir = (
        output_root
        / "03_phylogeny"
    )

    for directory in (
        qa_dir,
        input_dir,
        context_dir,
        phylo_dir,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    protein_map_path = (
        pangenome
        / "04_orthogroups"
        / "02_family_matrices"
        / "protein_to_family_map_v01.tsv.gz"
    )
    manifest_path = (
        pangenome
        / "00_manifest"
        / "rumen447_master_manifest_v01.tsv"
    )
    normalized_path = (
        pangenome
        / "11_MCRII_locus_transfer"
        / "02_neighborhoods"
        / "MCRII_15_normalized_neighborhood_order_v01.tsv.gz"
    )
    mcrab_tree_path = (
        pangenome
        / "11_MCRII_locus_transfer"
        / "03_phylogeny"
        / "MCRII_15_McrAB_tree_v01.treefile"
    )
    species_tree_path = (
        pangenome
        / "11_MCRII_locus_transfer"
        / "01_inputs"
        / "Methanobrevibacter146_species_tree_v01.treefile"
    )
    linked_annotation_path = (
        pangenome
        / "09_HypA_MCRII_module"
        / "03_neighborhood_annotation"
        / "01_parsed"
        / "MCRII_HypA_8_neighborhood_integrated_annotations_v01.tsv"
    )
    all_linked_instance_path = (
        pangenome
        / "07_MCR_candidate_neighborhoods"
        / "01_family_instances"
        / "candidate_protein_MCR_linkage_instances_v01.tsv.gz"
    )
    phase10c_family_path = (
        pangenome
        / "05_quality_aware_pangenome"
        / "01_prevalence"
        / "family_quality_prevalence_summary_v01.tsv.gz"
    )

    for path in (
        protein_map_path,
        manifest_path,
        normalized_path,
        mcrab_tree_path,
        species_tree_path,
        linked_annotation_path,
        all_linked_instance_path,
        phase10c_family_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    protein_map = read_tsv(
        protein_map_path,
        dtype=str,
    )
    manifest = read_tsv(
        manifest_path,
        dtype=str,
    )
    normalized = read_tsv(
        normalized_path
    )
    linked_annotation = read_tsv(
        linked_annotation_path
    )
    all_linked_instances = read_tsv(
        all_linked_instance_path
    )
    family_summary = read_tsv(
        phase10c_family_path
    )

    selected_map = protein_map[
        protein_map[
            "family_id"
        ].isin(
            CASSETTE_FAMILIES
        )
    ].copy()
    selected_map = selected_map.merge(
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
            ]
        ],
        on="analysis_id",
        how="left",
        validate="many_to_one",
    )

    if selected_map[
        "prodigal_gff"
    ].eq(
        ""
    ).any():
        raise SystemExit(
            "Some cassette-family proteins lack GFF paths"
        )

    coordinates = []
    sequences: dict[
        str,
        str,
    ] = {}

    for analysis_id, group in selected_map.groupby(
        "analysis_id",
        sort=True,
    ):
        gff = parse_gff(
            Path(
                group[
                    "prodigal_gff"
                ].iloc[
                    0
                ]
            ),
            analysis_id,
        )
        mapped = map_proteins_to_gff(
            gff,
            group[
                "protein_id"
            ].tolist(),
        )
        coordinates.append(
            mapped
        )
        sequences.update(
            extract_sequences(
                Path(
                    group[
                        "prodigal_faa"
                    ].iloc[
                        0
                    ]
                ),
                set(
                    group[
                        "protein_id"
                    ]
                ),
            )
        )

    coordinate_table = pd.concat(
        coordinates,
        ignore_index=True,
    )
    instances = selected_map.merge(
        coordinate_table,
        on=[
            "protein_id",
            "analysis_id",
        ],
        how="left",
        validate="one_to_one",
    )

    if not instances[
        "coordinate_mapping_status"
    ].eq(
        "MAPPED"
    ).all():
        missing = instances.loc[
            ~instances[
                "coordinate_mapping_status"
            ].eq(
                "MAPPED"
            ),
            "protein_id",
        ].head(
            10
        ).tolist()
        raise SystemExit(
            "Cassette-family coordinate mapping failed: "
            + ", ".join(
                missing
            )
        )

    if len(
        sequences
    ) != len(
        instances
    ):
        raise SystemExit(
            "Not all cassette-family protein sequences "
            "were recovered"
        )

    instances[
        "protein_length_aa"
    ] = instances[
        "protein_id"
    ].map(
        lambda protein_id: len(
            sequences[
                protein_id
            ]
        )
    )
    instances[
        "family_short_name"
    ] = instances[
        "family_id"
    ].map(
        {
            family_id: specification[
                "short_name"
            ]
            for family_id, specification
            in CASSETTE_FAMILIES.items()
        }
    )

    linked = normalized[
        normalized[
            "linked_HypA_present"
        ].map(
            bool_value
        )
    ].copy()
    linked_clusters = set(
        linked[
            "selected_cluster_id"
        ]
    )

    if len(
        linked_clusters
    ) != EXPECTED[
        "linked_clusters"
    ]:
        raise SystemExit(
            "Expected eight linked clusters"
        )

    linked_instances = linked[
        linked[
            "family_id"
        ].isin(
            CASSETTE_FAMILIES
        )
    ].copy()
    linked_counts = (
        linked_instances.groupby(
            "family_id"
        )[
            "selected_cluster_id"
        ].nunique()
    )

    for family_id in CASSETTE_FAMILIES:
        observed = int(
            linked_counts.get(
                family_id,
                0,
            )
        )

        if observed != 8:
            raise SystemExit(
                f"{family_id} occurs in {observed}/8 "
                "linked representative loci"
            )

    linked_instance_map = {
        (
            row[
                "family_id"
            ],
            row[
                "selected_cluster_id"
            ],
        ): row[
            "protein_id"
        ]
        for _, row in (
            linked_instances.iterrows()
        )
    }

    triples = detect_electron_transfer_triples(
        instances
    )
    linked_hypa_instances = all_linked_instances[
        all_linked_instances[
            "family_id"
        ].eq(
            "OG0002535"
        )
        & all_linked_instances[
            "MCR_lineage"
        ].eq(
            "MCRII"
        )
        & all_linked_instances[
            "within_5kb_MCR_locus"
        ].map(
            bool_value
        )
    ][
        [
            "protein_id",
            "cluster_id",
            "MCR_locus_id",
            "analysis_id",
        ]
    ].drop_duplicates(
        subset=[
            "protein_id",
        ]
    )

    if (
        len(
            linked_hypa_instances
        )
        != 16
        or linked_hypa_instances[
            "cluster_id"
        ].nunique()
        != 8
    ):
        raise SystemExit(
            "Expected 16 MCRII-linked OG0002535 "
            "protein instances across eight ANI clusters; "
            f"observed proteins={len(linked_hypa_instances)}, "
            f"clusters="
            f"{linked_hypa_instances['cluster_id'].nunique()}"
        )

    cassette_occurrences = (
        attach_hypa_to_triples(
            triples,
            instances,
            linked_hypa_instances,
        )
    )

    if not cassette_occurrences.empty:
        cassette_occurrences = (
            cassette_occurrences.merge(
                manifest[
                    [
                        "analysis_id",
                        "cluster_id",
                        "assigned_species",
                    ]
                ],
                on="analysis_id",
                how="left",
                validate="many_to_one",
            )
        )

    instances.to_csv(
        context_dir
        / "four_family_all_protein_instances_v01.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    triples.to_csv(
        context_dir
        / "global_electron_transfer_triple_occurrences_v01.tsv",
        sep="\t",
        index=False,
    )
    cassette_occurrences.to_csv(
        context_dir
        / "global_four_gene_cassette_occurrences_v01.tsv",
        sep="\t",
        index=False,
    )

    # Choose one sequence per family per ANI cluster.
    representatives = choose_cluster_representatives(
        instances,
        linked_instance_map,
    )
    representatives.to_csv(
        input_dir
        / "four_family_cluster_representatives_v01.tsv",
        sep="\t",
        index=False,
    )

    family_counts = (
        representatives.groupby(
            "family_id"
        )[
            "cluster_id"
        ].nunique()
    )
    expected_prevalence = {
        "OG0000155": 117,
        "OG0000234": 115,
        "OG0001650": 40,
        "OG0002535": 8,
    }

    for family_id, expected in (
        expected_prevalence.items()
    ):
        observed = int(
            family_counts.get(
                family_id,
                0,
            )
        )

        if observed != expected:
            raise SystemExit(
                f"{family_id} cluster prevalence changed: "
                f"expected={expected}; observed={observed}"
            )

    family_registry = pd.DataFrame(
        [
            {
                "family_id": (
                    family_id
                ),
                "short_name": (
                    specification[
                        "short_name"
                    ]
                ),
                "functional_annotation": (
                    specification[
                        "annotation"
                    ]
                ),
                "all_protein_instances": int(
                    instances[
                        "family_id"
                    ].eq(
                        family_id
                    ).sum()
                ),
                "all_genomes": int(
                    instances.loc[
                        instances[
                            "family_id"
                        ].eq(
                            family_id
                        ),
                        "analysis_id",
                    ].nunique()
                ),
                "all_ANI_clusters": int(
                    family_counts[
                        family_id
                    ]
                ),
                "linked_locus_clusters": int(
                    linked_counts[
                        family_id
                    ]
                ),
            }
            for family_id, specification
            in CASSETTE_FAMILIES.items()
        ]
    )
    family_registry.to_csv(
        input_dir
        / "linked_cassette_family_registry_v01.tsv",
        sep="\t",
        index=False,
    )

    for family_id, specification in (
        CASSETTE_FAMILIES.items()
    ):
        subset = representatives[
            representatives[
                "family_id"
            ].eq(
                family_id
            )
        ]

        with (
            phylo_dir
            / f"{family_id}_all_cluster_representatives_v01.faa"
        ).open(
            "w",
            encoding="utf-8",
        ) as handle:
            SeqIO.write(
                [
                    SeqRecord(
                        Seq(
                            sequences[
                                row[
                                    "protein_id"
                                ]
                            ]
                        ),
                        id=row[
                            "cluster_id"
                        ],
                        description=(
                            f"protein={row['protein_id']} "
                            f"linked_copy="
                            f"{row['cluster_id'] in linked_clusters} "
                            f"species={row['assigned_species'] or 'Unclassified'}"
                        ),
                    )
                    for _, row in subset.iterrows()
                ],
                handle,
                "fasta",
            )

        linked_subset = subset[
            subset[
                "cluster_id"
            ].isin(
                linked_clusters
            )
        ]

        if len(
            linked_subset
        ) != 8:
            raise SystemExit(
                f"{family_id} linked-copy FASTA has "
                f"{len(linked_subset)} sequences"
            )

        with (
            phylo_dir
            / f"{family_id}_8_linked_copies_v01.faa"
        ).open(
            "w",
            encoding="utf-8",
        ) as handle:
            SeqIO.write(
                [
                    SeqRecord(
                        Seq(
                            sequences[
                                row[
                                    "protein_id"
                                ]
                            ]
                        ),
                        id=row[
                            "cluster_id"
                        ],
                        description=(
                            f"protein={row['protein_id']} "
                            f"species={row['assigned_species'] or 'Unclassified'}"
                        ),
                    )
                    for _, row in linked_subset.iterrows()
                ],
                handle,
                "fasta",
            )

    # Freeze the reference McrAB and species trees.
    (
        input_dir
        / "MCRII_15_McrAB_tree_v01.treefile"
    ).write_bytes(
        mcrab_tree_path.read_bytes()
    )
    (
        input_dir
        / "Methanobrevibacter146_species_tree_v01.treefile"
    ).write_bytes(
        species_tree_path.read_bytes()
    )

    # Functional annotation and spacing for the eight linked loci.
    linked_annotation_subset = (
        linked_annotation[
            linked_annotation[
                "family_id"
            ].isin(
                CASSETTE_FAMILIES
            )
        ].copy()
    )
    linked_annotation_subset.to_csv(
        input_dir
        / "linked_8_locus_cassette_functional_annotations_v01.tsv",
        sep="\t",
        index=False,
    )

    spacing_rows = []

    for cluster_id, group in linked_instances.groupby(
        "selected_cluster_id",
        sort=True,
    ):
        family = group.set_index(
            "family_id"
        )
        ordered = group.sort_values(
            "normalized_midpoint_from_mcrB_bp"
        )
        spacing_rows.append(
            {
                "cluster_id": (
                    cluster_id
                ),
                "GTDB_species": (
                    group[
                        "GTDB_species"
                    ].iloc[
                        0
                    ]
                ),
                "ordered_family_signature": (
                    "|".join(
                        ordered[
                            "family_id"
                        ]
                    )
                ),
                "OG0000155_position_bp": float(
                    family.loc[
                        "OG0000155",
                        "normalized_midpoint_from_mcrB_bp",
                    ]
                ),
                "OG0000234_position_bp": float(
                    family.loc[
                        "OG0000234",
                        "normalized_midpoint_from_mcrB_bp",
                    ]
                ),
                "OG0001650_position_bp": float(
                    family.loc[
                        "OG0001650",
                        "normalized_midpoint_from_mcrB_bp",
                    ]
                ),
                "OG0002535_position_bp": float(
                    family.loc[
                        "OG0002535",
                        "normalized_midpoint_from_mcrB_bp",
                    ]
                ),
                "electron_triple_strand": (
                    family.loc[
                        "OG0001650",
                        "normalized_gene_strand",
                    ]
                ),
                "HypA_strand": (
                    family.loc[
                        "OG0002535",
                        "normalized_gene_strand",
                    ]
                ),
                "opposite_transcriptional_orientation": (
                    family.loc[
                        "OG0001650",
                        "normalized_gene_strand",
                    ]
                    != family.loc[
                        "OG0002535",
                        "normalized_gene_strand",
                    ]
                ),
            }
        )

    spacing = pd.DataFrame(
        spacing_rows
    )
    spacing.to_csv(
        input_dir
        / "linked_8_locus_cassette_spacing_v01.tsv",
        sep="\t",
        index=False,
    )

    phase10c_subset = family_summary[
        family_summary[
            "family_id"
        ].isin(
                CASSETTE_FAMILIES
        )
    ].copy()
    phase10c_subset.to_csv(
        input_dir
        / "linked_cassette_family_global_prevalence_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        (
            "cassette_families",
            len(
                CASSETTE_FAMILIES
            ),
        ),
        (
            "all_family_protein_instances",
            len(
                instances
            ),
        ),
        (
            "coordinate_mapped_instances",
            int(
                instances[
                    "coordinate_mapping_status"
                ].eq(
                    "MAPPED"
                ).sum()
            ),
        ),
        (
            "electron_transfer_triple_occurrences",
            len(
                triples
            ),
        ),
        (
            "electron_transfer_triple_ANI_clusters",
            triples[
                "analysis_id"
            ].map(
                manifest.set_index(
                    "analysis_id"
                )[
                    "cluster_id"
                ].to_dict()
            ).nunique()
            if not triples.empty
            else 0,
        ),
        (
            "quadruple_cassette_occurrences",
            int(
                cassette_occurrences[
                    "quadruple_cassette_present"
                ].map(
                    bool_value
                ).sum()
            )
            if not cassette_occurrences.empty
            else 0,
        ),
        (
            "MCRII_linked_cassette_occurrences",
            int(
                cassette_occurrences[
                    "MCRII_linked_cassette"
                ].map(
                    bool_value
                ).sum()
            )
            if not cassette_occurrences.empty
            else 0,
        ),
        (
            "linked_clusters",
            len(
                linked_clusters
            ),
        ),
        (
            "all_MCRII_linked_HypA_protein_instances",
            len(
                linked_hypa_instances
            ),
        ),
        (
            "all_MCRII_linked_HypA_genomes",
            linked_hypa_instances[
                "analysis_id"
            ].nunique(),
        ),
        (
            "cluster_representative_sequences",
            len(
                representatives
            ),
        ),
        (
            "linked_loci_with_opposite_triple_HypA_orientation",
            int(
                spacing[
                    "opposite_transcriptional_orientation"
                ].map(
                    bool_value
                ).sum()
            ),
        ),
    ]
    write_metrics(
        qa_dir
        / "phase10j_input_QA_v01.tsv",
        qa_rows,
    )

    checks = {
        "all_instances_coordinate_mapped": (
            len(
                instances
            )
            == int(
                instances[
                    "coordinate_mapping_status"
                ].eq(
                    "MAPPED"
                ).sum()
            )
        ),
        "all_instances_sequence_recovered": (
            len(
                sequences
            )
            == len(
                instances
            )
        ),
        "four_families_in_all_8_linked_loci": (
            linked_counts.eq(
                8
            ).all()
            and len(
                linked_counts
            )
            == 4
        ),
        "global_cluster_prevalence_frozen": (
            all(
                int(
                    family_counts[
                        family_id
                    ]
                )
                == expected
                for family_id, expected
                in expected_prevalence.items()
            )
        ),
        "all_8_loci_have_divergent_triple_and_HypA": (
            spacing[
                "opposite_transcriptional_orientation"
            ].map(
                bool_value
            ).all()
        ),
        "all_16_linked_HypA_instances_used_for_context": (
            len(
                linked_hypa_instances
            )
            == 16
            and linked_hypa_instances[
                "cluster_id"
            ].nunique()
            == 8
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
        / "phase10j_input_expected_checks_v01.tsv",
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
            "Phase 10J input checks failed: "
            + ", ".join(
                failed
            )
        )

    print(
        "Phase 10J input QA:"
    )

    for metric, value in qa_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] Global cassette contexts and "
        "family phylogeny inputs were prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
