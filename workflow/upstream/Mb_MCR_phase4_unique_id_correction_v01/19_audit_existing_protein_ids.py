#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from Bio import SeqIO


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    source_dir = analysis / "05_mcr_extraction" / "01_prodigal"
    outdir = analysis / "04_qc" / "02_protein_id_audit"
    outdir.mkdir(parents=True, exist_ok=True)

    faa_files = sorted(source_dir.glob("*.faa"))
    rows = []
    total_sequences = 0
    total_duplicate_occurrences = 0
    genomes_with_duplicates = 0

    for faa in faa_files:
        counts = Counter()
        for record in SeqIO.parse(str(faa), "fasta"):
            counts[record.id] += 1
            total_sequences += 1

        duplicate_ids = {
            protein_id: count
            for protein_id, count in counts.items()
            if count > 1
        }
        duplicate_occurrences = sum(
            count - 1 for count in duplicate_ids.values()
        )
        if duplicate_ids:
            genomes_with_duplicates += 1
            total_duplicate_occurrences += duplicate_occurrences

        rows.append({
            "analysis_id": faa.stem,
            "protein_sequences": sum(counts.values()),
            "unique_protein_ids": len(counts),
            "duplicated_protein_ids": len(duplicate_ids),
            "duplicate_occurrences": duplicate_occurrences,
            "example_duplicate_ids": "|".join(
                list(sorted(duplicate_ids))[:10]
            ),
        })

    with (
        outdir / "existing_protein_id_audit_v01.tsv"
    ).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]) if rows else [
                "analysis_id",
                "protein_sequences",
                "unique_protein_ids",
                "duplicated_protein_ids",
                "duplicate_occurrences",
                "example_duplicate_ids",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = [
        ("faa_files", len(faa_files)),
        ("total_protein_sequences", total_sequences),
        ("genomes_with_duplicated_protein_ids", genomes_with_duplicates),
        ("total_duplicate_occurrences", total_duplicate_occurrences),
    ]

    with (
        outdir / "existing_protein_id_audit_summary_v01.tsv"
    ).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(
            handle, delimiter="\t", lineterminator="\n"
        )
        writer.writerow(["metric", "value"])
        writer.writerows(summary)

    for key, value in summary:
        print(f"{key}: {value}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
