#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def write_fasta(record: SeqRecord, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8") as handle:
        SeqIO.write([record], handle, "fasta")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    phase8d_table = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "01_tables"
        / "C452A_candidate_contig_boundary_corrected_v01.tsv"
    )
    full_contigs = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "02_sequences"
        / "C452A_candidate_full_contigs_v01.fna"
    )
    resolution_path = (
        analysis
        / "15_C452A_raw_read_validation"
        / "01_manifest"
        / "C452A_exact_read_link_resolution_v01.tsv"
    )
    run_manifest_path = (
        analysis
        / "15_C452A_raw_read_validation"
        / "01_manifest"
        / "C452A_exact_run_file_manifest_v01.tsv"
    )

    for path in (
        phase8d_table,
        full_contigs,
        resolution_path,
        run_manifest_path,
    ):
        if not path.is_file():
            raise SystemExit(f"Required input missing: {path}")

    candidates = pd.read_csv(
        phase8d_table,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    resolution = pd.read_csv(
        resolution_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    runs = pd.read_csv(
        run_manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    contig_records = {
        record.id: record
        for record in SeqIO.parse(full_contigs, "fasta")
    }

    out = (
        analysis
        / "15_C452A_raw_read_validation"
        / "02_mapping_inputs"
    )
    out.mkdir(parents=True, exist_ok=True)

    mapping_rows = []

    ready = resolution[
        resolution["read_link_resolution_status"].eq(
            "READY_EXACT_SINGLE_RUN"
        )
    ].copy()

    for _, candidate in ready.iterrows():
        analysis_id = candidate["analysis_id"]
        haplotype_id = candidate["haplotype_id"]

        candidate_row = candidates[
            candidates["analysis_id"].eq(analysis_id)
        ]

        if len(candidate_row) != 1:
            raise SystemExit(
                f"Candidate row not unique: {analysis_id}"
            )

        candidate_row = candidate_row.iloc[0]

        matching_records = [
            record
            for record_id, record in contig_records.items()
            if (
                haplotype_id in record_id
                and analysis_id in record_id
            )
        ]

        if len(matching_records) != 1:
            raise SystemExit(
                f"Full contig record not unique: "
                f"{haplotype_id} {analysis_id}"
            )

        source_record = matching_records[0]
        reference_id = "C452A_reference_contig"

        reference_record = SeqRecord(
            seq=source_record.seq,
            id=reference_id,
            name=reference_id,
            description=(
                f"haplotype={haplotype_id} "
                f"analysis_id={analysis_id} "
                f"original_contig={candidate_row['contig_id']}"
            ),
        )

        candidate_dir = (
            out
            / f"{candidate['evidence_level']}_{haplotype_id}"
        )
        reference_path = candidate_dir / "reference_contig.fna"
        write_fasta(reference_record, reference_path)

        run_accession = candidate[
            "exact_linked_run_accessions"
        ]

        run_row = runs[
            (runs["analysis_id"].eq(analysis_id))
            & (runs["run_accession"].eq(run_accession))
        ]

        if len(run_row) != 1:
            raise SystemExit(
                f"Exact run metadata missing or nonunique: "
                f"{analysis_id} {run_accession}"
            )

        run_row = run_row.iloc[0]

        strand = int(
            candidate_row["gene_strand_numeric"]
        )

        variant_coding_codon = "GCT"
        canonical_coding_codon = "TGT"

        if strand == 1:
            variant_genomic_codon = variant_coding_codon
            canonical_genomic_codon = canonical_coding_codon
        elif strand == -1:
            variant_genomic_codon = str(
                Seq(variant_coding_codon).reverse_complement()
            )
            canonical_genomic_codon = str(
                Seq(canonical_coding_codon).reverse_complement()
            )
        else:
            raise SystemExit(f"Unexpected strand: {strand}")

        mapping_rows.append(
            {
                "evidence_level": candidate["evidence_level"],
                "haplotype_id": haplotype_id,
                "analysis_id": analysis_id,
                "cluster_id": candidate["cluster_id"],
                "assembly_accession": candidate[
                    "assembly_accession"
                ],
                "run_accession": run_accession,
                "reference_fasta": str(reference_path),
                "reference_contig_id": reference_id,
                "original_contig_id": candidate_row["contig_id"],
                "contig_length_bp": candidate_row["contig_length_bp"],
                "gene_strand_numeric": strand,
                "codon_start_1based": candidate_row[
                    "focal_genomic_codon_start"
                ],
                "codon_end_1based": candidate_row[
                    "focal_genomic_codon_end"
                ],
                "variant_coding_codon": variant_coding_codon,
                "canonical_coding_codon": canonical_coding_codon,
                "variant_genomic_codon": variant_genomic_codon,
                "canonical_genomic_codon": canonical_genomic_codon,
                "library_layout": run_row.get("library_layout", ""),
                "library_strategy": run_row.get(
                    "library_strategy", ""
                ),
                "library_source": run_row.get("library_source", ""),
                "instrument_platform": run_row.get(
                    "instrument_platform", ""
                ),
                "fastq_ftp": run_row.get("fastq_ftp", ""),
                "fastq_md5": run_row.get("fastq_md5", ""),
                "fastq_bytes": run_row.get("fastq_bytes", ""),
                "submitted_ftp": run_row.get("submitted_ftp", ""),
                "submitted_md5": run_row.get("submitted_md5", ""),
                "submitted_bytes": run_row.get("submitted_bytes", ""),
            }
        )

    mapping = pd.DataFrame(mapping_rows)

    mapping.to_csv(
        out / "C452A_exact_read_mapping_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = [
        ("ready_candidates", len(ready)),
        ("mapping_manifest_rows", len(mapping)),
        (
            "references_created",
            len(list(out.rglob("reference_contig.fna"))),
        ),
    ]

    with (
        out / "phase8e_mapping_input_QA_v01.tsv"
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
        writer.writerows(qa)

    for key, value in qa:
        print(f"{key}: {value}")

    print("[DONE] Exact-run mapping inputs were prepared.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
