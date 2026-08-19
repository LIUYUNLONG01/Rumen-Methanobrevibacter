#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


CONTIG_ORDINAL_PATTERN = re.compile(
    r"\|ctg(\d+)$"
)


def open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(
            path,
            "rt",
            encoding="utf-8",
        )

    return path.open(
        "r",
        encoding="utf-8",
    )


def sequence_hash(sequence: str) -> str:
    return hashlib.sha256(
        sequence.upper().encode("ascii")
    ).hexdigest()


def canonical_sequence_hash(
    sequence: str,
) -> str:
    sequence = sequence.upper()
    reverse = str(
        Seq(sequence).reverse_complement()
    )

    canonical = min(
        sequence,
        reverse,
    )

    return sequence_hash(canonical)


def parse_bool(value: object) -> bool:
    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def resolve_source_contig(
    source_fasta: Path,
    unique_contig_id: str,
    minimum_length: int,
    cache: dict[Path, list[SeqRecord]],
) -> tuple[str, str, int]:
    if source_fasta not in cache:
        with open_text(source_fasta) as handle:
            cache[source_fasta] = list(
                SeqIO.parse(
                    handle,
                    "fasta",
                )
            )

    records = cache[source_fasta]

    exact = [
        record
        for record in records
        if record.id == unique_contig_id
    ]

    if len(exact) == 1:
        record = exact[0]
        method = "EXACT_RECORD_ID"

    elif len(exact) > 1:
        raise RuntimeError(
            f"Duplicate exact contig IDs in "
            f"{source_fasta}: {unique_contig_id}"
        )

    else:
        match = CONTIG_ORDINAL_PATTERN.search(
            unique_contig_id
        )

        if not match:
            raise RuntimeError(
                f"Could not parse contig ordinal: "
                f"{unique_contig_id}"
            )

        ordinal = int(match.group(1))

        if not (
            1 <= ordinal <= len(records)
        ):
            raise RuntimeError(
                f"Contig ordinal outside FASTA range: "
                f"{source_fasta}; "
                f"ordinal={ordinal}; "
                f"records={len(records)}"
            )

        record = records[
            ordinal - 1
        ]
        method = "SOURCE_FASTA_ORDINAL"

    sequence = str(
        record.seq
    ).upper()

    if len(sequence) < minimum_length:
        raise RuntimeError(
            f"Resolved contig shorter than gene end: "
            f"{unique_contig_id}; "
            f"length={len(sequence)}; "
            f"minimum={minimum_length}"
        )

    return (
        sequence,
        record.id,
        len(records),
    )


def mcr_class(
    row: pd.Series,
    candidate_lookup: dict[str, str],
) -> str:
    haplotype = row[
        "haplotype_id"
    ]

    if haplotype in candidate_lookup:
        return (
            f"C452A_{candidate_lookup[haplotype]}"
        )

    if parse_bool(
        row["is_MCRII_like"]
    ):
        return "MCRII_CANONICAL_CYS"

    if parse_bool(
        row["is_MCRI_like"]
    ):
        return "MCRI"

    return "UNRESOLVED_MCRA"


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

    protein_path = (
        analysis
        / "10_target_mcr_evolution"
        / "01_inputs"
        / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    )
    candidate_path = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "01_tables"
        / "C452A_candidate_contig_boundary_corrected_v01.tsv"
    )
    candidate_contigs_path = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "02_sequences"
        / "C452A_candidate_full_contigs_v01.fna"
    )
    a_reference_path = (
        analysis
        / "16_A_project_level_read_screen"
        / "00_manifest"
        / "A_candidate_reference_contig_v04.fna"
    )
    a_metadata_path = (
        analysis
        / "16_A_project_level_read_screen"
        / "00_manifest"
        / "A_candidate_reference_metadata_v04.tsv"
    )

    required = [
        protein_path,
        candidate_path,
        candidate_contigs_path,
        a_reference_path,
        a_metadata_path,
    ]

    for path in required:
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    proteins = pd.read_csv(
        protein_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    candidates = pd.read_csv(
        candidate_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    a_metadata = pd.read_csv(
        a_metadata_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(proteins) != 242:
        raise SystemExit(
            f"Expected 242 target McrA proteins; "
            f"observed {len(proteins)}"
        )

    if len(candidates) != 3:
        raise SystemExit(
            f"Expected 3 C452A candidates; "
            f"observed {len(candidates)}"
        )

    if len(a_metadata) != 1:
        raise SystemExit(
            "Expected one A-candidate reference row"
        )

    candidate_lookup = dict(
        zip(
            candidates[
                "haplotype_id"
            ],
            candidates[
                "evidence_level"
            ],
        )
    )

    candidate_full_contigs = {}

    for record in SeqIO.parse(
        candidate_contigs_path,
        "fasta",
    ):
        for _, row in candidates.iterrows():
            if (
                row["haplotype_id"]
                in record.id
                and row["analysis_id"]
                in record.id
            ):
                candidate_full_contigs[
                    row["haplotype_id"]
                ] = str(
                    record.seq
                ).upper()

    if set(candidate_full_contigs) != set(
        candidates["haplotype_id"]
    ):
        raise SystemExit(
            "Could not recover all three C452A "
            "candidate full contigs"
        )

    a_reference_records = list(
        SeqIO.parse(
            a_reference_path,
            "fasta",
        )
    )

    if len(a_reference_records) != 1:
        raise SystemExit(
            "A-candidate reference FASTA must "
            "contain exactly one record"
        )

    a_reference_sequence = str(
        a_reference_records[0].seq
    ).upper()

    a_haplotype = candidates.loc[
        candidates[
            "evidence_level"
        ].eq("A"),
        "haplotype_id",
    ].iloc[0]

    if (
        sequence_hash(
            a_reference_sequence
        )
        != sequence_hash(
            candidate_full_contigs[
                a_haplotype
            ]
        )
    ):
        raise SystemExit(
            "Phase 16 A-reference sequence does not "
            "match the Phase 8D A-candidate contig"
        )

    out = (
        analysis
        / "17_competitive_McrA_contig_QA"
    )
    input_dir = out / "00_inputs"
    input_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    source_cache: dict[
        Path,
        list[SeqRecord]
    ] = {}
    raw_rows = []

    for _, row in proteins.iterrows():
        source_fasta = Path(
            row[
                "source_snapshot_fasta"
            ]
        ).expanduser()

        if not source_fasta.is_file():
            raise SystemExit(
                f"Source genome FASTA missing: "
                f"{source_fasta}"
            )

        sequence, source_record_id, genome_contig_count = (
            resolve_source_contig(
                source_fasta=source_fasta,
                unique_contig_id=row[
                    "contig_id"
                ],
                minimum_length=int(
                    row["gene_end"]
                ),
                cache=source_cache,
            )
        )

        if (
            row["haplotype_id"]
            in candidate_full_contigs
        ):
            expected = (
                candidate_full_contigs[
                    row["haplotype_id"]
                ]
            )

            if sequence_hash(
                sequence
            ) != sequence_hash(
                expected
            ):
                raise SystemExit(
                    f"C452A candidate source-contig "
                    f"mismatch: "
                    f"{row['haplotype_id']} "
                    f"{row['analysis_id']}"
                )

        raw_rows.append(
            {
                "canonical_contig_hash": (
                    canonical_sequence_hash(
                        sequence
                    )
                ),
                "forward_contig_hash": (
                    sequence_hash(
                        sequence
                    )
                ),
                "contig_sequence": sequence,
                "contig_length_bp": (
                    len(sequence)
                ),
                "source_record_id": (
                    source_record_id
                ),
                "genome_contig_count": (
                    genome_contig_count
                ),
                "haplotype_id": row[
                    "haplotype_id"
                ],
                "protein_id": row[
                    "protein_id"
                ],
                "analysis_id": row[
                    "analysis_id"
                ],
                "cluster_id": row[
                    "cluster_id"
                ],
                "assigned_species": row[
                    "assigned_species"
                ],
                "locus_type": row[
                    "locus_type"
                ],
                "mcr_class": mcr_class(
                    row,
                    candidate_lookup,
                ),
                "contig_id": row[
                    "contig_id"
                ],
                "gene_start": row[
                    "gene_start"
                ],
                "gene_end": row[
                    "gene_end"
                ],
                "gene_strand_numeric": row[
                    "gene_strand_numeric"
                ],
                "source_snapshot_fasta": str(
                    source_fasta
                ),
            }
        )

    raw = pd.DataFrame(
        raw_rows
    )

    grouped_rows = []
    fasta_records = []
    reference_counter = 0

    for canonical_hash, group in raw.groupby(
        "canonical_contig_hash",
        sort=True,
    ):
        is_a_candidate = (
            group[
                "mcr_class"
            ].eq("C452A_A").any()
        )

        if is_a_candidate:
            reference_id = "CANDIDATE_A"
            sequence = (
                a_reference_sequence
            )
        else:
            reference_counter += 1
            reference_id = (
                f"COMP{reference_counter:04d}"
            )
            sequence = group.iloc[0][
                "contig_sequence"
            ]

        classes = sorted(
            set(
                group[
                    "mcr_class"
                ]
            )
        )
        haplotypes = sorted(
            set(
                group[
                    "haplotype_id"
                ]
            )
        )
        analysis_ids = sorted(
            set(
                group[
                    "analysis_id"
                ]
            )
        )
        clusters = sorted(
            set(
                group[
                    "cluster_id"
                ]
            )
        )
        species = sorted(
            {
                value
                for value in group[
                    "assigned_species"
                ]
                if value
            }
        )
        locus_types = sorted(
            set(
                group[
                    "locus_type"
                ]
            )
        )

        grouped_rows.append(
            {
                "reference_id": (
                    reference_id
                ),
                "is_A_candidate": (
                    is_a_candidate
                ),
                "canonical_contig_hash": (
                    canonical_hash
                ),
                "reference_sequence_hash": (
                    sequence_hash(
                        sequence
                    )
                ),
                "reference_length_bp": (
                    len(sequence)
                ),
                "mcr_classes": ";".join(
                    classes
                ),
                "McrA_protein_count": (
                    len(group)
                ),
                "haplotype_count": (
                    len(haplotypes)
                ),
                "haplotype_ids": ";".join(
                    haplotypes
                ),
                "analysis_id_count": (
                    len(analysis_ids)
                ),
                "analysis_ids": ";".join(
                    analysis_ids
                ),
                "ANI99_clusters": ";".join(
                    clusters
                ),
                "GTDB_species": ";".join(
                    species
                ),
                "locus_types": ";".join(
                    locus_types
                ),
                "source_contig_ids": (
                    ";".join(
                        sorted(
                            set(
                                group[
                                    "contig_id"
                                ]
                            )
                        )
                    )
                ),
            }
        )

        fasta_records.append(
            SeqRecord(
                seq=Seq(sequence),
                id=reference_id,
                name=reference_id,
                description=(
                    f"classes={','.join(classes)} "
                    f"haplotypes={','.join(haplotypes)} "
                    f"analyses={len(analysis_ids)}"
                ),
            )
        )

    manifest = pd.DataFrame(
        grouped_rows
    ).sort_values(
        [
            "is_A_candidate",
            "reference_id",
        ],
        ascending=[
            False,
            True,
        ],
    )

    a_rows = manifest[
        manifest[
            "reference_id"
        ].eq("CANDIDATE_A")
    ]

    if len(a_rows) != 1:
        raise SystemExit(
            f"Expected one CANDIDATE_A panel "
            f"reference; observed {len(a_rows)}"
        )

    exact_candidate_duplicates = (
        int(
            a_rows.iloc[0][
                "analysis_id_count"
            ]
        )
        - 1
    )

    panel_path = (
        input_dir
        / "Methanobrevibacter_McrA_contig_competition_panel_v01.fna"
    )

    with panel_path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            fasta_records,
            handle,
            "fasta",
        )

    manifest.to_csv(
        input_dir
        / "Methanobrevibacter_McrA_contig_competition_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    raw.drop(
        columns=[
            "contig_sequence",
        ]
    ).to_csv(
        input_dir
        / "Methanobrevibacter_McrA242_source_contig_resolution_v01.tsv",
        sep="\t",
        index=False,
    )

    metadata = a_metadata.iloc[0].to_dict()
    metadata.update(
        {
            "competition_reference_id": (
                "CANDIDATE_A"
            ),
            "competition_panel_fasta": (
                str(panel_path)
            ),
            "competition_panel_references": (
                len(manifest)
            ),
            "candidate_exact_or_reverse_complement_duplicate_source_contigs": (
                exact_candidate_duplicates
            ),
        }
    )

    pd.DataFrame(
        [metadata]
    ).to_csv(
        input_dir
        / "A_candidate_competition_metadata_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = [
        (
            "target_McrA_proteins",
            len(proteins),
        ),
        (
            "source_contigs_resolved",
            len(raw),
        ),
        (
            "unique_forward_contig_sequences",
            raw[
                "forward_contig_hash"
            ].nunique(),
        ),
        (
            "unique_RC_invariant_contig_sequences",
            len(manifest),
        ),
        (
            "competition_panel_references",
            len(manifest),
        ),
        (
            "MCRII_contig_references",
            int(
                manifest[
                    "mcr_classes"
                ].str.contains(
                    "MCRII"
                ).sum()
            ),
        ),
        (
            "MCRI_contig_references",
            int(
                manifest[
                    "mcr_classes"
                ].str.contains(
                    r"(^|;)MCRI(;|$)",
                    regex=True,
                ).sum()
            ),
        ),
        (
            "C452A_candidate_references",
            int(
                manifest[
                    "mcr_classes"
                ].str.contains(
                    "C452A_"
                ).sum()
            ),
        ),
        (
            "candidate_exact_or_RC_duplicate_source_contigs",
            exact_candidate_duplicates,
        ),
    ]

    with (
        input_dir
        / "competition_panel_QA_v01.tsv"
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
        writer.writerow(
            [
                "metric",
                "value",
            ]
        )
        writer.writerows(qa)

    for key, value in qa:
        print(f"{key}: {value}")

    print(
        "\n[DONE] Competitive McrA-contig "
        "reference panel prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
