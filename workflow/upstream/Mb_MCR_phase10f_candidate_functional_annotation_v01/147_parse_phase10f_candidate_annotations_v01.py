#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO


KO_PATTERN = re.compile(
    r"^K\d{5}$"
)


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


def parse_kofam(
    path: Path,
) -> pd.DataFrame:
    rows = []

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if (
                not line.strip()
                or line.startswith("#")
            ):
                continue

            fields = line.rstrip(
                "\n"
            ).split("\t")

            ko_index = next(
                (
                    index
                    for index, value
                    in enumerate(
                        fields
                    )
                    if KO_PATTERN.match(
                        value.strip()
                    )
                ),
                None,
            )

            if ko_index is None:
                continue

            marker = (
                fields[0].strip()
                if fields
                else ""
            )

            if marker == "*":
                query_id = (
                    fields[
                        ko_index - 1
                    ].strip()
                )
                threshold_pass = True
            else:
                query_id = (
                    fields[0].strip()
                )
                threshold_pass = (
                    marker.startswith(
                        "*"
                    )
                )

            ko = fields[
                ko_index
            ].strip()
            threshold = (
                pd.to_numeric(
                    fields[
                        ko_index + 1
                    ],
                    errors="coerce",
                )
                if len(
                    fields
                )
                > ko_index + 1
                else np.nan
            )
            score = (
                pd.to_numeric(
                    fields[
                        ko_index + 2
                    ],
                    errors="coerce",
                )
                if len(
                    fields
                )
                > ko_index + 2
                else np.nan
            )
            evalue = (
                pd.to_numeric(
                    fields[
                        ko_index + 3
                    ],
                    errors="coerce",
                )
                if len(
                    fields
                )
                > ko_index + 3
                else np.nan
            )
            definition = (
                "\t".join(
                    fields[
                        ko_index + 4:
                    ]
                ).strip()
                if len(
                    fields
                )
                > ko_index + 4
                else ""
            )

            if (
                not threshold_pass
                and np.isfinite(
                    threshold
                )
                and np.isfinite(
                    score
                )
            ):
                threshold_pass = bool(
                    score >= threshold
                )

            rows.append(
                {
                    "query_id": (
                        query_id
                    ),
                    "KO": ko,
                    "KO_threshold": (
                        threshold
                    ),
                    "KO_score": score,
                    "KO_evalue": (
                        evalue
                    ),
                    "KO_definition": (
                        definition
                    ),
                    "KO_threshold_pass": (
                        threshold_pass
                    ),
                }
            )

    return pd.DataFrame(
        rows
    )


def parse_pfam_domtblout(
    path: Path,
) -> pd.DataFrame:
    rows = []

    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if (
                not line.strip()
                or line.startswith("#")
            ):
                continue

            fields = line.rstrip(
                "\n"
            ).split(
                maxsplit=22
            )

            if len(
                fields
            ) < 22:
                continue

            rows.append(
                {
                    "query_id": (
                        fields[3]
                    ),
                    "Pfam_name": (
                        fields[0]
                    ),
                    "Pfam_accession": (
                        fields[1]
                    ),
                    "Pfam_full_evalue": float(
                        fields[6]
                    ),
                    "Pfam_full_score": float(
                        fields[7]
                    ),
                    "Pfam_domain_i_evalue": float(
                        fields[12]
                    ),
                    "Pfam_domain_score": float(
                        fields[13]
                    ),
                    "Pfam_hmm_from": int(
                        fields[15]
                    ),
                    "Pfam_hmm_to": int(
                        fields[16]
                    ),
                    "Pfam_alignment_from": int(
                        fields[17]
                    ),
                    "Pfam_alignment_to": int(
                        fields[18]
                    ),
                    "Pfam_envelope_from": int(
                        fields[19]
                    ),
                    "Pfam_envelope_to": int(
                        fields[20]
                    ),
                    "Pfam_accuracy": float(
                        fields[21]
                    ),
                    "Pfam_description": (
                        fields[22]
                        if len(
                            fields
                        )
                        > 22
                        else ""
                    ),
                }
            )

    return pd.DataFrame(
        rows
    )


def parse_swissprot(
    path: Path,
) -> pd.DataFrame:
    columns = [
        "query_id",
        "SwissProt_subject_id",
        "SwissProt_percent_identity",
        "SwissProt_alignment_length",
        "query_length",
        "subject_length",
        "SwissProt_evalue",
        "SwissProt_bitscore",
        "SwissProt_query_coverage",
        "SwissProt_title",
    ]
    table = pd.read_csv(
        path,
        sep="\t",
        names=columns,
        header=None,
        dtype={
            "query_id": str,
            "SwissProt_subject_id": str,
            "SwissProt_title": str,
        },
        keep_default_na=False,
    )

    numeric = [
        "SwissProt_percent_identity",
        "SwissProt_alignment_length",
        "query_length",
        "subject_length",
        "SwissProt_evalue",
        "SwissProt_bitscore",
        "SwissProt_query_coverage",
    ]

    for column in numeric:
        table[
            column
        ] = pd.to_numeric(
            table[
                column
            ],
            errors="coerce",
        )

    return table


def summarize_hits(
    table: pd.DataFrame,
    query_column: str,
    sort_columns: list[str],
    ascending: list[bool],
    aggregate_columns: dict[
        str,
        tuple[str, object],
    ],
) -> pd.DataFrame:
    if table.empty:
        return pd.DataFrame(
            columns=[
                query_column,
            ]
        )

    ordered = table.sort_values(
        sort_columns,
        ascending=ascending,
        na_position="last",
    )
    rows = []

    for query_id, group in ordered.groupby(
        query_column,
        sort=False,
    ):
        first = group.iloc[
            0
        ].to_dict()
        result = {
            query_column: (
                query_id
            ),
        }

        for output_column, (
            source_column,
            function,
        ) in aggregate_columns.items():
            if function == "first":
                result[
                    output_column
                ] = first.get(
                    source_column,
                    ""
                )
            elif function == "join_unique":
                result[
                    output_column
                ] = ";".join(
                    dict.fromkeys(
                        str(
                            value
                        )
                        for value in group[
                            source_column
                        ]
                        if str(
                            value
                        ).strip()
                    )
                )
            elif function == "count":
                result[
                    output_column
                ] = len(
                    group
                )
            else:
                raise ValueError(
                    function
                )

        rows.append(
            result
        )

    return pd.DataFrame(
        rows
    )


def sequence_features(
    fasta: Path,
) -> pd.DataFrame:
    rows = []

    for record in SeqIO.parse(
        fasta,
        "fasta",
    ):
        sequence = str(
            record.seq
        ).upper().rstrip(
            "*"
        )
        cysteine_count = sequence.count(
            "C"
        )
        cys_cluster_matches = re.findall(
            r"C.{0,3}C",
            sequence,
        )

        rows.append(
            {
                "query_id": (
                    record.id
                ),
                "sequence_length_aa": len(
                    sequence
                ),
                "cysteine_count": (
                    cysteine_count
                ),
                "cysteine_fraction": (
                    cysteine_count
                    / len(
                        sequence
                    )
                    if sequence
                    else np.nan
                ),
                "Cys_pair_motifs_gap0to3": len(
                    cys_cluster_matches
                ),
                "has_CXXC_like_motif": bool(
                    cys_cluster_matches
                ),
                "N_terminal_30aa": (
                    sequence[
                        :30
                    ]
                ),
                "C_terminal_30aa": (
                    sequence[
                        -30:
                    ]
                ),
            }
        )

    return pd.DataFrame(
        rows
    )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--annotation-root",
        required=True,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    annotation_root = Path(
        args.annotation_root
    ).expanduser().resolve()

    phase10e = (
        analysis
        / "20_rumen_pangenome"
        / "07_MCR_candidate_neighborhoods"
    )
    fasta = (
        phase10e
        / "04_sequences"
        / "candidate_family_representatives_v01.faa"
    )
    manifest_path = (
        phase10e
        / "05_annotation_manifest"
        / "candidate_family_annotation_manifest_v01.tsv"
    )
    linkage_path = (
        phase10e
        / "03_candidate_prioritization"
        / "candidate_family_physical_linkage_summary_v01.tsv"
    )
    neighborhoods_path = (
        phase10e
        / "02_MCR_neighborhoods"
        / "MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz"
    )
    kofam_path = (
        annotation_root
        / "01_raw"
        / "kofam_detail_v01.tsv"
    )
    pfam_path = (
        annotation_root
        / "01_raw"
        / "pfam_domtblout_v01.tsv"
    )
    swiss_path = (
        annotation_root
        / "01_raw"
        / "swissprot_hits_v01.tsv"
    )

    for path in (
        fasta,
        manifest_path,
        linkage_path,
        neighborhoods_path,
        kofam_path,
        pfam_path,
        swiss_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    manifest = read_tsv(
        manifest_path
    )
    linkage = read_tsv(
        linkage_path
    )
    neighborhoods = read_tsv(
        neighborhoods_path
    )
    features = sequence_features(
        fasta
    )
    kofam = parse_kofam(
        kofam_path
    )
    pfam = parse_pfam_domtblout(
        pfam_path
    )
    swiss = parse_swissprot(
        swiss_path
    )

    if len(
        manifest
    ) != 388:
        raise SystemExit(
            f"Expected 388 candidate representatives; "
            f"observed {len(manifest)}"
        )

    manifest[
        "query_id"
    ] = (
        manifest[
            "family_id"
        ]
        + "|"
        + manifest[
            "representative_protein_id"
        ]
    )

    if set(
        manifest[
            "query_id"
        ]
    ) != set(
        features[
            "query_id"
        ]
    ):
        raise SystemExit(
            "Representative FASTA IDs differ from "
            "the annotation manifest"
        )

    kofam_summary = summarize_hits(
        table=kofam,
        query_column="query_id",
        sort_columns=[
            "KO_threshold_pass",
            "KO_score",
            "KO_evalue",
        ],
        ascending=[
            False,
            False,
            True,
        ],
        aggregate_columns={
            "best_KO": (
                "KO",
                "first",
            ),
            "best_KO_definition": (
                "KO_definition",
                "first",
            ),
            "best_KO_score": (
                "KO_score",
                "first",
            ),
            "best_KO_threshold": (
                "KO_threshold",
                "first",
            ),
            "best_KO_evalue": (
                "KO_evalue",
                "first",
            ),
            "best_KO_threshold_pass": (
                "KO_threshold_pass",
                "first",
            ),
            "all_KO_hits": (
                "KO",
                "join_unique",
            ),
            "KOfam_hit_count": (
                "KO",
                "count",
            ),
        },
    )

    pfam_summary = summarize_hits(
        table=pfam,
        query_column="query_id",
        sort_columns=[
            "Pfam_domain_i_evalue",
            "Pfam_domain_score",
        ],
        ascending=[
            True,
            False,
        ],
        aggregate_columns={
            "best_Pfam_accession": (
                "Pfam_accession",
                "first",
            ),
            "best_Pfam_name": (
                "Pfam_name",
                "first",
            ),
            "best_Pfam_description": (
                "Pfam_description",
                "first",
            ),
            "best_Pfam_domain_evalue": (
                "Pfam_domain_i_evalue",
                "first",
            ),
            "best_Pfam_domain_score": (
                "Pfam_domain_score",
                "first",
            ),
            "all_Pfam_accessions": (
                "Pfam_accession",
                "join_unique",
            ),
            "all_Pfam_names": (
                "Pfam_name",
                "join_unique",
            ),
            "Pfam_domain_hit_count": (
                "Pfam_accession",
                "count",
            ),
        },
    )

    swiss_summary = summarize_hits(
        table=swiss,
        query_column="query_id",
        sort_columns=[
            "SwissProt_bitscore",
            "SwissProt_evalue",
        ],
        ascending=[
            False,
            True,
        ],
        aggregate_columns={
            "best_SwissProt_subject": (
                "SwissProt_subject_id",
                "first",
            ),
            "best_SwissProt_title": (
                "SwissProt_title",
                "first",
            ),
            "best_SwissProt_identity": (
                "SwissProt_percent_identity",
                "first",
            ),
            "best_SwissProt_query_coverage": (
                "SwissProt_query_coverage",
                "first",
            ),
            "best_SwissProt_evalue": (
                "SwissProt_evalue",
                "first",
            ),
            "best_SwissProt_bitscore": (
                "SwissProt_bitscore",
                "first",
            ),
            "SwissProt_hit_count": (
                "SwissProt_subject_id",
                "count",
            ),
        },
    )

    combined = (
        manifest.merge(
            features,
            on="query_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            kofam_summary,
            on="query_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            pfam_summary,
            on="query_id",
            how="left",
            validate="one_to_one",
        )
        .merge(
            swiss_summary,
            on="query_id",
            how="left",
            validate="one_to_one",
        )
    )

    combined[
        "best_KO_threshold_pass"
    ] = combined[
        "best_KO_threshold_pass"
    ].map(
        lambda value: str(
            value
        ).strip().lower()
        == "true"
    )
    combined[
        "has_Pfam_hit"
    ] = combined[
        "best_Pfam_accession"
    ].fillna(
        ""
    ).ne(
        ""
    )
    combined[
        "has_SwissProt_hit"
    ] = combined[
        "best_SwissProt_subject"
    ].fillna(
        ""
    ).ne(
        ""
    )

    confidence = []
    functional_label = []

    for _, row in combined.iterrows():
        if bool(
            row[
                "is_curated_MCR_family"
            ]
        ):
            current_confidence = (
                "CURATED_POSITIVE_CONTROL"
            )
            label = (
                row[
                    "MCR_subunits"
                ]
                or "MCR family"
            )

        elif bool(
            row[
                "best_KO_threshold_pass"
            ]
        ):
            current_confidence = (
                "HIGH_KOFAM_THRESHOLD"
            )
            label = (
                row[
                    "best_KO_definition"
                ]
                or row[
                    "best_KO"
                ]
            )

        elif (
            bool(
                row[
                    "has_Pfam_hit"
                ]
            )
            and bool(
                row[
                    "has_SwissProt_hit"
                ]
            )
            and pd.to_numeric(
                row[
                    "best_SwissProt_evalue"
                ],
                errors="coerce",
            )
            <= 1e-20
            and pd.to_numeric(
                row[
                    "best_SwissProt_query_coverage"
                ],
                errors="coerce",
            )
            >= 70
        ):
            current_confidence = (
                "HIGH_DOMAIN_AND_REVIEWED_HOMOLOGY"
            )
            label = (
                row[
                    "best_SwissProt_title"
                ]
                or row[
                    "best_Pfam_name"
                ]
            )

        elif bool(
            row[
                "has_Pfam_hit"
            ]
        ):
            current_confidence = (
                "MODERATE_PFAM_DOMAIN"
            )
            label = (
                row[
                    "best_Pfam_description"
                ]
                or row[
                    "best_Pfam_name"
                ]
            )

        elif bool(
            row[
                "has_SwissProt_hit"
            ]
        ):
            current_confidence = (
                "MODERATE_REVIEWED_HOMOLOGY"
            )
            label = (
                row[
                    "best_SwissProt_title"
                ]
            )

        else:
            current_confidence = (
                "UNANNOTATED"
            )
            label = (
                "hypothetical protein"
            )

        confidence.append(
            current_confidence
        )
        functional_label.append(
            label
        )

    combined[
        "annotation_confidence_v01"
    ] = confidence
    combined[
        "functional_label_v01"
    ] = functional_label

    combined = combined.merge(
        linkage[
            [
                "family_id",
                "linkage_class_v01",
                "MCRII_positive_family_clusters",
                "MCRII_clusters_with_family_within20kb",
                "MCRII_species_with_family_within20kb",
                "MCRII_median_minimum_distance_bp",
            ]
        ],
        on="family_id",
        how="left",
        validate="one_to_one",
        suffixes=(
            "",
            "_linkage",
        ),
    )

    output_dir = (
        annotation_root
        / "02_parsed"
    )
    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    combined.to_csv(
        output_dir
        / "candidate_family_integrated_annotations_v01.tsv",
        sep="\t",
        index=False,
    )
    kofam.to_csv(
        output_dir
        / "candidate_KOfam_all_hits_v01.tsv",
        sep="\t",
        index=False,
    )
    pfam.to_csv(
        output_dir
        / "candidate_Pfam_all_domains_v01.tsv",
        sep="\t",
        index=False,
    )
    swiss.to_csv(
        output_dir
        / "candidate_SwissProt_all_hits_v01.tsv",
        sep="\t",
        index=False,
    )

    formal = combined[
        combined[
            "priority_class"
        ].isin(
            [
                "P0_MCR_LOCUS_CONTROL",
                "P1_FORMAL_TIER1",
                "P2_FORMAL_TIER2",
            ]
        )
    ].copy()
    formal.to_csv(
        output_dir
        / "formal_candidate_integrated_annotations_v01.tsv",
        sep="\t",
        index=False,
    )

    og = combined[
        combined[
            "family_id"
        ].eq(
            "OG0002535"
        )
    ].copy()

    if len(
        og
    ) != 1:
        raise SystemExit(
            "Expected one OG0002535 annotation row"
        )

    og_neighborhood = neighborhoods[
        neighborhoods[
            "family_id"
        ].eq(
            "OG0002535"
        )
    ].copy()
    og_neighborhood.to_csv(
        output_dir
        / "OG0002535_MCRII_neighborhood_instances_v01.tsv",
        sep="\t",
        index=False,
    )
    og.to_csv(
        output_dir
        / "OG0002535_integrated_annotation_v01.tsv",
        sep="\t",
        index=False,
    )

    confidence_counts = (
        combined[
            "annotation_confidence_v01"
        ]
        .value_counts()
        .rename_axis(
            "annotation_confidence_v01"
        )
        .reset_index(
            name="family_count"
        )
    )
    confidence_counts.to_csv(
        output_dir
        / "annotation_confidence_counts_v01.tsv",
        sep="\t",
        index=False,
    )

    qa_rows = [
        (
            "candidate_representatives",
            len(
                combined
            ),
        ),
        (
            "formal_representatives",
            len(
                formal
            ),
        ),
        (
            "KOfam_threshold_pass_families",
            int(
                combined[
                    "best_KO_threshold_pass"
                ].sum()
            ),
        ),
        (
            "families_with_Pfam_domain",
            int(
                combined[
                    "has_Pfam_hit"
                ].sum()
            ),
        ),
        (
            "families_with_SwissProt_hit",
            int(
                combined[
                    "has_SwissProt_hit"
                ].sum()
            ),
        ),
        (
            "unannotated_families",
            int(
                combined[
                    "annotation_confidence_v01"
                ].eq(
                    "UNANNOTATED"
                ).sum()
            ),
        ),
        (
            "OG0002535_sequence_length_aa",
            int(
                og[
                    "sequence_length_aa"
                ].iloc[
                    0
                ]
            ),
        ),
        (
            "OG0002535_cysteine_count",
            int(
                og[
                    "cysteine_count"
                ].iloc[
                    0
                ]
            ),
        ),
        (
            "OG0002535_has_Cys_pair_motif",
            bool(
                og[
                    "has_CXXC_like_motif"
                ].iloc[
                    0
                ]
            ),
        ),
        (
            "OG0002535_neighborhood_instances",
            len(
                og_neighborhood
            ),
        ),
    ]
    write_metrics(
        output_dir
        / "phase10f_candidate_annotation_QA_v01.tsv",
        qa_rows,
    )

    print(
        "Phase 10F candidate annotation QA:"
    )

    for metric, value in qa_rows:
        print(
            f"{metric}: {value}"
        )

    print(
        "\nOG0002535 integrated annotation:"
    )
    print(
        og[
            [
                "family_id",
                "functional_label_v01",
                "annotation_confidence_v01",
                "best_KO",
                "best_Pfam_name",
                "best_SwissProt_subject",
                "sequence_length_aa",
                "cysteine_count",
                "Cys_pair_motifs_gap0to3",
                "linkage_class_v01",
            ]
        ].to_string(
            index=False
        )
    )

    print(
        "\n[DONE] Candidate functional annotations "
        "were integrated."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
