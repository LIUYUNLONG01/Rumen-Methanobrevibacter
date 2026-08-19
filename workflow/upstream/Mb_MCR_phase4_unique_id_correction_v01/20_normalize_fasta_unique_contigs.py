#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path

from Bio import SeqIO


def open_text(path: Path, mode: str):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-fasta", required=True)
    parser.add_argument("--analysis-id", required=True)
    parser.add_argument("--output-fasta", required=True)
    parser.add_argument("--output-map", required=True)
    args = parser.parse_args()

    input_path = Path(args.input_fasta).expanduser().resolve()
    output_path = Path(args.output_fasta)
    map_path = Path(args.output_map)
    analysis_id = args.analysis_id.strip()

    if not input_path.exists():
        raise FileNotFoundError(input_path)
    if not analysis_id or any(char.isspace() for char in analysis_id):
        raise ValueError(f"Invalid analysis ID: {analysis_id!r}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    map_path.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    total_bp = 0
    seen_original_ids: dict[str, int] = {}

    with open_text(input_path, "rt") as source, output_path.open(
        "w", encoding="utf-8"
    ) as target, map_path.open(
        "w", encoding="utf-8", newline=""
    ) as mapping:
        writer = csv.writer(
            mapping, delimiter="\t", lineterminator="\n"
        )
        writer.writerow([
            "analysis_id",
            "normalized_contig_id",
            "contig_ordinal",
            "original_id",
            "original_description",
            "sequence_length_bp",
            "original_id_occurrence",
        ])

        for count, record in enumerate(
            SeqIO.parse(source, "fasta"), start=1
        ):
            normalized_id = f"{analysis_id}|ctg{count:06d}"
            original_id = record.id
            original_description = record.description.replace(
                "\t", " "
            ).replace("\r", " ").replace("\n", " ")

            seen_original_ids[original_id] = (
                seen_original_ids.get(original_id, 0) + 1
            )
            length = len(record.seq)
            total_bp += length

            target.write(f">{normalized_id}\n")
            sequence = str(record.seq).upper()
            for start in range(0, length, 80):
                target.write(sequence[start:start + 80] + "\n")

            writer.writerow([
                analysis_id,
                normalized_id,
                count,
                original_id,
                original_description,
                length,
                seen_original_ids[original_id],
            ])

    if count == 0:
        raise ValueError(f"No FASTA records found: {input_path}")

    print(
        f"analysis_id={analysis_id};contigs={count};"
        f"total_bp={total_bp};output={output_path}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
