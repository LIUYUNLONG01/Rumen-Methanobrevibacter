#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


CIGAR_PATTERN = re.compile(r"(\d+)([MIDNSHP=X])")


def decode_alignment(
    pos_1based: int,
    cigar: str,
    sequence: str,
    qualities: str,
) -> dict[int, tuple[str, int]]:
    reference_position = pos_1based
    query_position = 0
    mapping: dict[int, tuple[str, int]] = {}

    for length_text, operation in CIGAR_PATTERN.findall(cigar):
        length = int(length_text)

        if operation in {"M", "=", "X"}:
            for offset in range(length):
                if query_position + offset >= len(sequence):
                    break

                quality = (
                    ord(qualities[query_position + offset]) - 33
                    if qualities != "*"
                    and query_position + offset < len(qualities)
                    else 0
                )
                mapping[reference_position + offset] = (
                    sequence[query_position + offset].upper(),
                    quality,
                )

            reference_position += length
            query_position += length

        elif operation in {"I", "S"}:
            query_position += length

        elif operation in {"D", "N"}:
            reference_position += length

        elif operation in {"H", "P"}:
            continue

        else:
            raise ValueError(f"Unsupported CIGAR operation: {operation}")

    return mapping


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument("--sam", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--contig", required=True)
    parser.add_argument("--codon-start", type=int, required=True)
    parser.add_argument("--codon-end", type=int, required=True)
    parser.add_argument("--variant-codon", required=True)
    parser.add_argument("--canonical-codon", required=True)
    parser.add_argument("--minimum-base-quality", type=int, default=20)

    args = parser.parse_args()

    if args.codon_end - args.codon_start != 2:
        raise SystemExit("Focal codon must span exactly three positions")

    codon_positions = list(
        range(args.codon_start, args.codon_end + 1)
    )

    template_observations: defaultdict[str, list[tuple[str, int]]] = (
        defaultdict(list)
    )
    base_counts = {
        position: Counter()
        for position in codon_positions
    }
    alignment_count = 0

    with Path(args.sam).open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for line in handle:
            if not line or line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 11:
                continue

            qname = fields[0]
            flag = int(fields[1])
            rname = fields[2]
            pos = int(fields[3])
            mapq = int(fields[4])
            cigar = fields[5]
            sequence = fields[9]
            qualities = fields[10]

            if rname != args.contig or cigar == "*":
                continue

            if flag & 0x4 or flag & 0x100 or flag & 0x800:
                continue

            mapping = decode_alignment(
                pos_1based=pos,
                cigar=cigar,
                sequence=sequence,
                qualities=qualities,
            )

            if not all(position in mapping for position in codon_positions):
                continue

            bases = []
            minimum_quality = 10**9

            for position in codon_positions:
                base, quality = mapping[position]
                bases.append(base)
                minimum_quality = min(minimum_quality, quality)

                if quality >= args.minimum_base_quality:
                    base_counts[position][base] += 1

            if minimum_quality < args.minimum_base_quality:
                continue

            codon = "".join(bases)

            if set(codon) <= {"A", "C", "G", "T"}:
                template_observations[qname].append((codon, mapq))
                alignment_count += 1

    template_codons = {}
    conflicting_templates = 0

    for qname, observations in template_observations.items():
        codons = {codon for codon, _ in observations}

        if len(codons) == 1:
            template_codons[qname] = next(iter(codons))
        else:
            conflicting_templates += 1

    codon_counts = Counter(template_codons.values())

    summary = [
        ("codon_start_1based", args.codon_start),
        ("codon_end_1based", args.codon_end),
        ("quality_filtered_spanning_alignments", alignment_count),
        ("quality_filtered_spanning_templates", len(template_codons)),
        ("conflicting_templates_excluded", conflicting_templates),
        ("variant_genomic_codon", args.variant_codon),
        (
            "variant_codon_templates",
            codon_counts[args.variant_codon],
        ),
        ("canonical_genomic_codon", args.canonical_codon),
        (
            "canonical_codon_templates",
            codon_counts[args.canonical_codon],
        ),
        (
            "other_codon_templates",
            sum(
                count
                for codon, count in codon_counts.items()
                if codon
                not in {args.variant_codon, args.canonical_codon}
            ),
        ),
        (
            "variant_template_fraction",
            (
                codon_counts[args.variant_codon] / len(template_codons)
                if template_codons
                else ""
            ),
        ),
    ]

    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    with prefix.with_suffix(".summary.tsv").open(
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
        writer.writerows(summary)

    with prefix.with_suffix(".codon_counts.tsv").open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(["genomic_codon", "template_count"])

        for codon, count in sorted(
            codon_counts.items(),
            key=lambda item: (-item[1], item[0]),
        ):
            writer.writerow([codon, count])

    with prefix.with_suffix(".base_counts.tsv").open(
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
            ["reference_position", "A", "C", "G", "T", "other"]
        )

        for position in codon_positions:
            counts = base_counts[position]
            writer.writerow(
                [
                    position,
                    counts["A"],
                    counts["C"],
                    counts["G"],
                    counts["T"],
                    sum(
                        count
                        for base, count in counts.items()
                        if base not in {"A", "C", "G", "T"}
                    ),
                ]
            )

    for key, value in summary:
        print(f"{key}: {value}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
