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


VARIANT_HAPLOTYPES = {
    "MCRA_HAP0021",
    "MCRA_HAP0025",
    "MCRA_HAP0054",
}

FASTA_SUFFIXES = (
    ".fna",
    ".fa",
    ".fasta",
    ".fna.gz",
    ".fa.gz",
    ".fasta.gz",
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


def sha256_sequence(sequence: str) -> str:
    return hashlib.sha256(
        sequence.upper().encode("ascii")
    ).hexdigest()


def find_cds_record(
    prodigal_root: Path,
    analysis_id: str,
    protein_id: str,
) -> tuple[str, str]:
    candidates = []

    for path in prodigal_root.rglob("*"):
        if not path.is_file():
            continue

        lower = path.name.lower()

        if (
            analysis_id in path.name
            and lower.endswith(
                (
                    ".genes.fna",
                    ".ffn",
                    ".cds.fna",
                    ".genes.fa",
                    ".cds.fa",
                )
            )
        ):
            candidates.append(path)

    matches = []

    for path in sorted(set(candidates)):
        for record in SeqIO.parse(path, "fasta"):
            if record.id == protein_id:
                matches.append(
                    (
                        str(record.seq).upper(),
                        str(path),
                    )
                )

    if not matches:
        raise FileNotFoundError(
            f"CDS not found for {protein_id}; "
            f"candidate files={candidates}"
        )

    sequences = {
        sequence
        for sequence, _ in matches
    }

    if len(sequences) != 1:
        raise RuntimeError(
            f"Different CDS sequences found for {protein_id}"
        )

    return (
        next(iter(sequences)),
        ";".join(
            sorted(
                {
                    path
                    for _, path in matches
                }
            )
        ),
    )


def parse_contig_ordinal(
    contig_id: str,
) -> int | None:
    match = re.search(
        r"\|ctg(\d+)$",
        contig_id,
    )

    if not match:
        return None

    return int(match.group(1))


def candidate_genome_fastas(
    analysis: Path,
    analysis_id: str,
    source_snapshot_fasta: Path,
) -> list[Path]:
    candidates = []

    if source_snapshot_fasta.is_file():
        candidates.append(
            source_snapshot_fasta.resolve()
        )

    roots = [
        analysis
        / "05_mcr_extraction_v2_unique_ids",
        analysis
        / "04_mcr_extraction",
        analysis
        / "02_genomes",
    ]

    for root in roots:
        if not root.is_dir():
            continue

        for path in root.rglob("*"):
            if not path.is_file():
                continue

            lower = path.name.lower()

            if analysis_id not in path.name:
                continue

            if not lower.endswith(
                FASTA_SUFFIXES
            ):
                continue

            if any(
                token in lower
                for token in (
                    ".genes.fna",
                    ".cds.fna",
                    ".ffn",
                    ".faa",
                    "protein",
                    "amino",
                )
            ):
                continue

            candidates.append(path.resolve())

    return sorted(set(candidates))


def resolve_contig(
    analysis: Path,
    analysis_id: str,
    contig_id: str,
    source_snapshot_fasta: Path,
    minimum_required_length: int,
) -> dict:
    candidates = candidate_genome_fastas(
        analysis=analysis,
        analysis_id=analysis_id,
        source_snapshot_fasta=(
            source_snapshot_fasta
        ),
    )

    ordinal = parse_contig_ordinal(
        contig_id
    )

    exact_matches = []
    ordinal_matches = []

    for path in candidates:
        records = []

        try:
            with open_text(path) as handle:
                records = list(
                    SeqIO.parse(
                        handle,
                        "fasta",
                    )
                )
        except Exception:
            continue

        for record in records:
            if record.id == contig_id:
                sequence = str(
                    record.seq
                ).upper()

                if (
                    len(sequence)
                    >= minimum_required_length
                ):
                    exact_matches.append(
                        (
                            sequence,
                            str(path),
                            record.id,
                        )
                    )

        if (
            path.resolve()
            == source_snapshot_fasta.resolve()
            and ordinal is not None
            and 1 <= ordinal <= len(records)
        ):
            record = records[
                ordinal - 1
            ]
            sequence = str(
                record.seq
            ).upper()

            if (
                len(sequence)
                >= minimum_required_length
            ):
                ordinal_matches.append(
                    (
                        sequence,
                        str(path),
                        record.id,
                    )
                )

    if exact_matches:
        match_type = "EXACT_UNIQUE_CONTIG_ID"
        matches = exact_matches
    elif ordinal_matches:
        match_type = (
            "SOURCE_FASTA_CONTIG_ORDINAL"
        )
        matches = ordinal_matches
    else:
        raise FileNotFoundError(
            f"Could not resolve full contig for "
            f"{analysis_id} {contig_id}; "
            f"candidate_fastas={candidates}"
        )

    sequence_hashes = {
        sha256_sequence(sequence)
        for sequence, _, _ in matches
    }

    if len(sequence_hashes) != 1:
        raise RuntimeError(
            f"Resolved contig candidates differ for "
            f"{analysis_id} {contig_id}"
        )

    sequence = matches[0][0]

    return {
        "sequence": sequence,
        "resolution_method": match_type,
        "resolved_fasta_files": ";".join(
            sorted(
                {
                    path
                    for _, path, _ in matches
                }
            )
        ),
        "resolved_source_record_ids": ";".join(
            sorted(
                {
                    record_id
                    for _, _, record_id in matches
                }
            )
        ),
        "contig_length_bp": len(sequence),
        "contig_sha256": sha256_sequence(
            sequence
        ),
        "candidate_fasta_count": len(
            candidates
        ),
    }


def write_records(
    records: list[SeqRecord],
    path: Path,
) -> None:
    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            records,
            handle,
            "fasta",
        )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--neighborhood-bp",
        type=int,
        default=10000,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    audit_path = (
        analysis
        / "13_C452A_lineage_audit"
        / "01_tables"
        / "MCRII_McrA27_C452_codon_and_contig_audit_v01.tsv"
    )
    evidence_path = (
        analysis
        / "13_C452A_lineage_audit"
        / "01_tables"
        / "C452A_evidence_scorecard_v02.tsv"
    )
    master_path = (
        analysis
        / "08_quality_taxonomy"
        / "02_quality_master"
        / "genome_quality_MCR_master_v02.tsv"
    )
    prodigal_root = (
        analysis
        / "05_mcr_extraction_v2_unique_ids"
        / "01_prodigal"
    )

    for path in (
        audit_path,
        evidence_path,
        master_path,
        prodigal_root,
    ):
        if not path.exists():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = (
        analysis
        / "14_C452A_candidate_locus_validation"
    )
    table_dir = out / "01_tables"
    sequence_dir = out / "02_sequences"

    table_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    sequence_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    audit = pd.read_csv(
        audit_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    evidence = pd.read_csv(
        evidence_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    master = pd.read_csv(
        master_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    variants = audit[
        audit["haplotype_id"].isin(
            VARIANT_HAPLOTYPES
        )
    ].copy()

    if len(variants) != 3:
        raise SystemExit(
            f"Expected 3 C452A variant rows; "
            f"observed {len(variants)}"
        )

    source_map = master.set_index(
        "analysis_id"
    )["source_snapshot_fasta"].to_dict()

    corrected_rows = []
    contig_records = []
    neighborhood_records = []
    allele_window_records = []

    for _, row in variants.iterrows():
        analysis_id = row["analysis_id"]
        haplotype_id = row["haplotype_id"]
        protein_id = row["protein_id"]
        contig_id = row["contig_id"]

        if analysis_id not in source_map:
            raise SystemExit(
                f"Source FASTA not found in quality master: "
                f"{analysis_id}"
            )

        source_snapshot_fasta = Path(
            source_map[analysis_id]
        ).expanduser()

        gene_start = int(
            row["gene_start"]
        )
        gene_end = int(
            row["gene_end"]
        )
        strand = int(
            row["gene_strand_numeric"]
        )
        raw_position = int(
            row["raw_protein_position"]
        )

        resolved = resolve_contig(
            analysis=analysis,
            analysis_id=analysis_id,
            contig_id=contig_id,
            source_snapshot_fasta=(
                source_snapshot_fasta
            ),
            minimum_required_length=max(
                gene_start,
                gene_end,
            ),
        )

        contig_sequence = resolved[
            "sequence"
        ]
        contig_length = len(
            contig_sequence
        )

        left_distance = (
            min(
                gene_start,
                gene_end,
            )
            - 1
        )
        right_distance = (
            contig_length
            - max(
                gene_start,
                gene_end,
            )
        )
        minimum_distance = min(
            left_distance,
            right_distance,
        )

        if strand == 1:
            codon_start = (
                gene_start
                + 3 * (
                    raw_position - 1
                )
            )
            codon_end = (
                codon_start + 2
            )
        elif strand == -1:
            codon_end = (
                gene_end
                - 3 * (
                    raw_position - 1
                )
            )
            codon_start = (
                codon_end - 2
            )
        else:
            raise SystemExit(
                f"Unexpected strand: {strand}"
            )

        genomic_codon = (
            contig_sequence[
                codon_start - 1:
                codon_end
            ]
        )

        oriented_codon = (
            genomic_codon
            if strand == 1
            else str(
                Seq(
                    genomic_codon
                ).reverse_complement()
            )
        )

        if oriented_codon != row[
            "coding_codon"
        ]:
            raise SystemExit(
                f"Contig codon does not match Prodigal CDS "
                f"for {analysis_id}: "
                f"{oriented_codon} != {row['coding_codon']}"
            )

        cds, cds_sources = find_cds_record(
            prodigal_root=prodigal_root,
            analysis_id=analysis_id,
            protein_id=protein_id,
        )

        extracted_gene = (
            contig_sequence[
                min(
                    gene_start,
                    gene_end,
                ) - 1:
                max(
                    gene_start,
                    gene_end,
                )
            ]
        )

        if strand == -1:
            extracted_gene = str(
                Seq(
                    extracted_gene
                ).reverse_complement()
            )

        cds_matches_contig = (
            extracted_gene == cds
        )

        if not cds_matches_contig:
            raise SystemExit(
                f"Full contig-extracted CDS does not match "
                f"Prodigal CDS for {analysis_id}"
            )

        neighborhood_start = max(
            1,
            min(
                gene_start,
                gene_end,
            )
            - args.neighborhood_bp,
        )
        neighborhood_end = min(
            contig_length,
            max(
                gene_start,
                gene_end,
            )
            + args.neighborhood_bp,
        )

        neighborhood = (
            contig_sequence[
                neighborhood_start - 1:
                neighborhood_end
            ]
        )

        if strand == -1:
            neighborhood = str(
                Seq(
                    neighborhood
                ).reverse_complement()
            )

        allele_start = max(
            1,
            codon_start - 90,
        )
        allele_end = min(
            contig_length,
            codon_end + 90,
        )
        allele_window = (
            contig_sequence[
                allele_start - 1:
                allele_end
            ]
        )

        if strand == -1:
            allele_window = str(
                Seq(
                    allele_window
                ).reverse_complement()
            )

        evidence_row = evidence[
            evidence[
                "haplotype_id"
            ].eq(haplotype_id)
        ].iloc[0]

        corrected_rows.append(
            {
                "evidence_level": evidence_row[
                    "evidence_level"
                ],
                "haplotype_id": haplotype_id,
                "analysis_id": analysis_id,
                "cluster_id": row[
                    "cluster_id"
                ],
                "GTDB_species": row[
                    "GTDB_species"
                ],
                "data_source": row[
                    "data_source"
                ],
                "source_group": row[
                    "source_group"
                ],
                "locus_type": row[
                    "locus_type"
                ],
                "checkm2_quality_tier": row[
                    "checkm2_quality_tier"
                ],
                "contig_id": contig_id,
                "contig_resolution_method": (
                    resolved[
                        "resolution_method"
                    ]
                ),
                "resolved_genome_fasta_files": (
                    resolved[
                        "resolved_fasta_files"
                    ]
                ),
                "resolved_source_record_ids": (
                    resolved[
                        "resolved_source_record_ids"
                    ]
                ),
                "candidate_genome_fasta_count": (
                    resolved[
                        "candidate_fasta_count"
                    ]
                ),
                "contig_length_bp": (
                    contig_length
                ),
                "contig_sha256": (
                    resolved[
                        "contig_sha256"
                    ]
                ),
                "gene_start": gene_start,
                "gene_end": gene_end,
                "gene_strand_numeric": (
                    strand
                ),
                "distance_to_left_contig_edge_bp": (
                    left_distance
                ),
                "distance_to_right_contig_edge_bp": (
                    right_distance
                ),
                "minimum_distance_to_contig_edge_bp": (
                    minimum_distance
                ),
                "contig_edge_warning_lt500bp": (
                    minimum_distance < 500
                ),
                "focal_raw_protein_position": (
                    raw_position
                ),
                "focal_genomic_codon_start": (
                    codon_start
                ),
                "focal_genomic_codon_end": (
                    codon_end
                ),
                "genomic_codon_reference_orientation": (
                    genomic_codon
                ),
                "coding_codon_McrA_orientation": (
                    oriented_codon
                ),
                "codon_matches_phase8c": (
                    oriented_codon
                    == row[
                        "coding_codon"
                    ]
                ),
                "full_contig_CDS_matches_Prodigal_CDS": (
                    cds_matches_contig
                ),
                "CDS_source_files": (
                    cds_sources
                ),
                "neighborhood_start_bp": (
                    neighborhood_start
                ),
                "neighborhood_end_bp": (
                    neighborhood_end
                ),
                "neighborhood_length_bp": (
                    len(neighborhood)
                ),
                "allele_window_start_bp": (
                    allele_start
                ),
                "allele_window_end_bp": (
                    allele_end
                ),
                "allele_window_length_bp": (
                    len(allele_window)
                ),
            }
        )

        contig_records.append(
            SeqRecord(
                seq=Seq(
                    contig_sequence
                ),
                id=(
                    f"{haplotype_id}|"
                    f"{analysis_id}|"
                    f"{contig_id}"
                ),
                description=(
                    f"cluster={row['cluster_id']} "
                    f"length={contig_length} "
                    f"gene={gene_start}-{gene_end} "
                    f"strand={strand}"
                ),
            )
        )

        neighborhood_records.append(
            SeqRecord(
                seq=Seq(neighborhood),
                id=(
                    f"{haplotype_id}|"
                    f"{analysis_id}|"
                    f"McrA_neighborhood"
                ),
                description=(
                    f"original_contig={contig_id} "
                    f"original_interval="
                    f"{neighborhood_start}-{neighborhood_end} "
                    f"oriented_to_McrA=yes"
                ),
            )
        )

        allele_window_records.append(
            SeqRecord(
                seq=Seq(
                    allele_window
                ),
                id=(
                    f"{haplotype_id}|"
                    f"{analysis_id}|"
                    f"C452A_allele_window"
                ),
                description=(
                    f"original_contig={contig_id} "
                    f"original_interval="
                    f"{allele_start}-{allele_end} "
                    f"codon={oriented_codon} "
                    f"oriented_to_McrA=yes"
                ),
            )
        )

    corrected = pd.DataFrame(
        corrected_rows
    ).sort_values(
        [
            "evidence_level",
            "haplotype_id",
        ]
    )

    corrected.to_csv(
        table_dir
        / "C452A_candidate_contig_boundary_corrected_v01.tsv",
        sep="\t",
        index=False,
    )

    write_records(
        contig_records,
        sequence_dir
        / "C452A_candidate_full_contigs_v01.fna",
    )
    write_records(
        neighborhood_records,
        sequence_dir
        / "C452A_candidate_McrA_10kb_neighborhoods_v01.fna",
    )
    write_records(
        allele_window_records,
        sequence_dir
        / "C452A_candidate_183nt_allele_windows_v01.fna",
    )

    qa = [
        ("candidate_loci", len(corrected)),
        (
            "full_contigs_resolved",
            int(
                corrected[
                    "contig_length_bp"
                ].notna().sum()
            ),
        ),
        (
            "full_contig_CDS_matches",
            int(
                corrected[
                    "full_contig_CDS_matches_Prodigal_CDS"
                ].sum()
            ),
        ),
        (
            "focal_codons_match_phase8c",
            int(
                corrected[
                    "codon_matches_phase8c"
                ].sum()
            ),
        ),
        (
            "candidates_lt500bp_from_either_contig_edge",
            int(
                corrected[
                    "contig_edge_warning_lt500bp"
                ].sum()
            ),
        ),
        (
            "minimum_candidate_contig_length_bp",
            corrected[
                "contig_length_bp"
            ].astype(int).min(),
        ),
        (
            "minimum_candidate_distance_to_either_edge_bp",
            corrected[
                "minimum_distance_to_contig_edge_bp"
            ].astype(int).min(),
        ),
    ]

    with (
        table_dir
        / "phase8d_candidate_contig_QA_summary_v01.tsv"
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
            ["metric", "value"]
        )
        writer.writerows(qa)

    for key, value in qa:
        print(f"{key}: {value}")

    print(
        "\nCorrected candidate contig boundaries:"
    )
    print(
        corrected[
            [
                "evidence_level",
                "haplotype_id",
                "analysis_id",
                "contig_length_bp",
                "distance_to_left_contig_edge_bp",
                "distance_to_right_contig_edge_bp",
                "minimum_distance_to_contig_edge_bp",
                "contig_edge_warning_lt500bp",
            ]
        ].to_string(index=False)
    )

    print(
        "\n[DONE] Candidate contigs and locus "
        "neighborhoods were resolved."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
