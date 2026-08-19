#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


FAMILIES = [
    "OG0000155",
    "OG0000234",
    "OG0001650",
    "OG0002535",
]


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
            f"Unequal sequence lengths in {path}"
        )

    return records


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--alignment-dir",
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

    alignment_dir = Path(
        args.alignment_dir
    ).resolve()
    output = Path(
        args.output
    ).resolve()
    partition = Path(
        args.partition_output
    ).resolve()

    alignments = {
        family_id: load_alignment(
            alignment_dir
            / f"{family_id}_8_linked_alignment_v01.faa"
        )
        for family_id in FAMILIES
    }
    tip_sets = [
        set(
            alignment
        )
        for alignment in alignments.values()
    ]

    if not all(
        tips
        == tip_sets[
            0
        ]
        for tips in tip_sets[
            1:
        ]
    ):
        raise SystemExit(
            "The four linked-family alignments have "
            "different cluster IDs"
        )

    starts = {}
    current = 1
    partition_lines = []

    for family_id in FAMILIES:
        length = len(
            next(
                iter(
                    alignments[
                        family_id
                    ].values()
                )
            )
        )
        starts[
            family_id
        ] = (
            current,
            current
            + length
            - 1,
        )
        partition_lines.append(
            f"AA, {family_id} = "
            f"{current}-"
            f"{current + length - 1}"
        )
        current += length

    with output.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            [
                SeqRecord(
                    Seq(
                        "".join(
                            alignments[
                                family_id
                            ][
                                cluster_id
                            ]
                            for family_id in (
                                FAMILIES
                            )
                        )
                    ),
                    id=cluster_id,
                    description=(
                        "linked four-gene cassette"
                    ),
                )
                for cluster_id in sorted(
                    tip_sets[
                        0
                    ]
                )
            ],
            handle,
            "fasta",
        )

    partition.write_text(
        "\n".join(
            partition_lines
        )
        + "\n",
        encoding="utf-8",
    )

    print(
        f"Sequences: {len(tip_sets[0])}"
    )
    print(
        f"Concatenated length: {current - 1}"
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
