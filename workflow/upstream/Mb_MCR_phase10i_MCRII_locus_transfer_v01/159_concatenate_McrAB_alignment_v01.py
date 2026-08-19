#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def load_alignment(
    path: Path,
) -> dict[str, str]:
    records = {
        record.id: str(
            record.seq
        )
        for record in SeqIO.parse(
            path,
            "fasta",
        )
    }

    if not records:
        raise RuntimeError(
            f"Empty alignment: {path}"
        )

    lengths = {
        len(
            sequence
        )
        for sequence in records.values()
    }

    if len(
        lengths
    ) != 1:
        raise RuntimeError(
            f"Alignment contains unequal lengths: "
            f"{path}"
        )

    return records


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--mcra-alignment",
        required=True,
    )
    parser.add_argument(
        "--mcrb-alignment",
        required=True,
    )
    parser.add_argument(
        "--output",
        required=True,
    )
    parser.add_argument(
        "--partition-output",
        required=True,
    )

    args = parser.parse_args()

    mcra_path = Path(
        args.mcra_alignment
    ).resolve()
    mcrb_path = Path(
        args.mcrb_alignment
    ).resolve()
    output = Path(
        args.output
    ).resolve()
    partition = Path(
        args.partition_output
    ).resolve()

    mcra = load_alignment(
        mcra_path
    )
    mcrb = load_alignment(
        mcrb_path
    )

    if set(
        mcra
    ) != set(
        mcrb
    ):
        raise SystemExit(
            "McrA and McrB alignments contain "
            "different cluster IDs"
        )

    mcra_length = len(
        next(
            iter(
                mcra.values()
            )
        )
    )
    mcrb_length = len(
        next(
            iter(
                mcrb.values()
            )
        )
    )

    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        mcrb[
                            cluster_id
                        ]
                        + mcra[
                            cluster_id
                        ]
                    ),
                    id=cluster_id,
                    description=(
                        "McrB+McrA concatenation"
                    ),
                )
                for cluster_id in sorted(
                    mcra
                )
            ],
            handle,
            "fasta",
        )

    partition.write_text(
        (
            f"AA, McrB = 1-{mcrb_length}\n"
            f"AA, McrA = "
            f"{mcrb_length + 1}-"
            f"{mcrb_length + mcra_length}\n"
        ),
        encoding="utf-8",
    )

    print(
        f"McrB alignment length: {mcrb_length}"
    )
    print(
        f"McrA alignment length: {mcra_length}"
    )
    print(
        f"Concatenated length: "
        f"{mcrb_length + mcra_length}"
    )
    print(
        f"Sequences: {len(mcra)}"
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
