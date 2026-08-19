#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def read_alignment(path: Path) -> dict[str, str]:
    records = {
        record.id: str(record.seq)
        for record in SeqIO.parse(str(path), "fasta")
    }
    if not records:
        raise ValueError(f"Empty alignment: {path}")
    lengths = {len(sequence) for sequence in records.values()}
    if len(lengths) != 1:
        raise ValueError(
            f"Alignment has inconsistent lengths: {path}"
        )
    return records


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mcrA", required=True)
    parser.add_argument("--mcrB", required=True)
    parser.add_argument("--mcrG", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--partition", required=True)
    args = parser.parse_args()

    alignments = {
        "McrA": read_alignment(Path(args.mcrA)),
        "McrB": read_alignment(Path(args.mcrB)),
        "McrG": read_alignment(Path(args.mcrG)),
    }

    ids = set(alignments["McrA"])
    if (
        set(alignments["McrB"]) != ids
        or set(alignments["McrG"]) != ids
    ):
        raise SystemExit(
            "McrA, McrB and McrG alignments have "
            "different sequence IDs"
        )

    lengths = {
        gene: len(next(iter(records.values())))
        for gene, records in alignments.items()
    }

    concatenated = []
    for sequence_id in sorted(ids):
        sequence = "".join(
            alignments[gene][sequence_id]
            for gene in ("McrA", "McrB", "McrG")
        )
        concatenated.append(
            SeqRecord(
                Seq(sequence),
                id=sequence_id,
                description="McrA_McrB_McrG_concatenated",
            )
        )

    SeqIO.write(
        concatenated,
        args.output,
        "fasta",
    )

    start = 1
    with Path(args.partition).open(
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write("#nexus\n")
        handle.write("begin sets;\n")
        for gene in ("McrA", "McrB", "McrG"):
            end = start + lengths[gene] - 1
            handle.write(
                f"  charset {gene} = {start}-{end};\n"
            )
            start = end + 1
        handle.write("end;\n")

    print(f"sequences={len(concatenated)}")
    print(f"partition_lengths={lengths}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
