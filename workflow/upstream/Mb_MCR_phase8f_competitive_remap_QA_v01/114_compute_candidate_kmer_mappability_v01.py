#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq


def canonical_kmer(kmer: str) -> str:
    reverse = str(
        Seq(kmer).reverse_complement()
    )

    return min(
        kmer,
        reverse,
    )


def region_summary(
    profile: pd.DataFrame,
    region: str,
    start: int,
    end: int,
) -> dict:
    subset = profile[
        profile[
            "kmer_end_1based"
        ].ge(start)
        &
        profile[
            "kmer_start_1based"
        ].le(end)
    ]

    return {
        "region": region,
        "region_start_1based": start,
        "region_end_1based": end,
        "overlapping_candidate_kmers": (
            len(subset)
        ),
        "unique_vs_competitors_kmers": (
            int(
                subset[
                    "unique_vs_competitors"
                ].sum()
            )
            if not subset.empty
            else 0
        ),
        "unique_vs_competitors_fraction": (
            float(
                subset[
                    "unique_vs_competitors"
                ].mean()
            )
            if not subset.empty
            else float("nan")
        ),
        "globally_single_copy_kmers": (
            int(
                subset[
                    "globally_single_copy"
                ].sum()
            )
            if not subset.empty
            else 0
        ),
        "globally_single_copy_fraction": (
            float(
                subset[
                    "globally_single_copy"
                ].mean()
            )
            if not subset.empty
            else float("nan")
        ),
        "maximum_competitor_copy_count": (
            int(
                subset[
                    "competitor_copy_count"
                ].max()
            )
            if not subset.empty
            else 0
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--kmer-sizes",
        default="31,51",
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    panel_path = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "00_inputs"
        / "Methanobrevibacter_McrA_contig_competition_panel_v01.fna"
    )
    metadata_path = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "00_inputs"
        / "A_candidate_competition_metadata_v01.tsv"
    )

    for path in (
        panel_path,
        metadata_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    records = {
        record.id: str(
            record.seq
        ).upper()
        for record in SeqIO.parse(
            panel_path,
            "fasta",
        )
    }

    if "CANDIDATE_A" not in records:
        raise SystemExit(
            "CANDIDATE_A missing from panel"
        )

    metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(metadata) != 1:
        raise SystemExit(
            "Expected one candidate metadata row"
        )

    metadata = metadata.iloc[0]
    candidate = records[
        "CANDIDATE_A"
    ]
    gene_start = int(
        metadata[
            "gene_start_1based"
        ]
    )
    gene_end = int(
        metadata[
            "gene_end_1based"
        ]
    )
    codon_start = int(
        metadata[
            "codon_start_1based"
        ]
    )
    codon_end = int(
        metadata[
            "codon_end_1based"
        ]
    )

    kmer_sizes = [
        int(value)
        for value in args.kmer_sizes.split(
            ","
        )
        if value.strip()
    ]

    out = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "03_kmer_mappability"
    )
    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    combined_summaries = []

    for k in kmer_sizes:
        all_counts = Counter()
        competitor_counts = Counter()

        for reference_id, sequence in (
            records.items()
        ):
            for index in range(
                0,
                len(sequence) - k + 1,
            ):
                kmer = sequence[
                    index:
                    index + k
                ]

                if set(kmer) - {
                    "A",
                    "C",
                    "G",
                    "T",
                }:
                    continue

                canonical = (
                    canonical_kmer(kmer)
                )
                all_counts[canonical] += 1

                if reference_id != (
                    "CANDIDATE_A"
                ):
                    competitor_counts[
                        canonical
                    ] += 1

        profile_rows = []

        for index in range(
            0,
            len(candidate) - k + 1,
        ):
            kmer = candidate[
                index:
                index + k
            ]

            if set(kmer) - {
                "A",
                "C",
                "G",
                "T",
            }:
                continue

            canonical = canonical_kmer(
                kmer
            )
            start = index + 1
            end = index + k

            profile_rows.append(
                {
                    "kmer_size": k,
                    "kmer_start_1based": (
                        start
                    ),
                    "kmer_end_1based": end,
                    "candidate_kmer": kmer,
                    "canonical_kmer": (
                        canonical
                    ),
                    "competitor_copy_count": (
                        competitor_counts[
                            canonical
                        ]
                    ),
                    "all_panel_copy_count": (
                        all_counts[
                            canonical
                        ]
                    ),
                    "unique_vs_competitors": (
                        competitor_counts[
                            canonical
                        ]
                        == 0
                    ),
                    "globally_single_copy": (
                        all_counts[
                            canonical
                        ]
                        == 1
                    ),
                    "overlaps_McrA_gene": (
                        end >= min(
                            gene_start,
                            gene_end,
                        )
                        and start <= max(
                            gene_start,
                            gene_end,
                        )
                    ),
                    "overlaps_focal_codon": (
                        end >= codon_start
                        and start <= codon_end
                    ),
                }
            )

        profile = pd.DataFrame(
            profile_rows
        )

        profile.to_csv(
            out
            / f"A_candidate_{k}mer_mappability_profile_v01.tsv",
            sep="\t",
            index=False,
        )

        regions = [
            (
                "whole_contig",
                1,
                len(candidate),
            ),
            (
                "McrA_gene",
                min(
                    gene_start,
                    gene_end,
                ),
                max(
                    gene_start,
                    gene_end,
                ),
            ),
            (
                "focal_plus_minus_100bp",
                max(
                    1,
                    codon_start - 100,
                ),
                min(
                    len(candidate),
                    codon_end + 100,
                ),
            ),
            (
                "focal_codon_overlapping_kmers",
                codon_start,
                codon_end,
            ),
            (
                "left_500bp",
                1,
                min(
                    500,
                    len(candidate),
                ),
            ),
            (
                "right_500bp",
                max(
                    1,
                    len(candidate) - 499,
                ),
                len(candidate),
            ),
        ]

        for region, start, end in regions:
            summary = region_summary(
                profile=profile,
                region=region,
                start=start,
                end=end,
            )
            summary[
                "kmer_size"
            ] = k
            combined_summaries.append(
                summary
            )

    summary_table = pd.DataFrame(
        combined_summaries
    )

    summary_table.to_csv(
        out
        / "A_candidate_kmer_mappability_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = [
        (
            "competition_panel_references",
            len(records),
        ),
        (
            "candidate_length_bp",
            len(candidate),
        ),
        (
            "kmer_sizes",
            ",".join(
                map(
                    str,
                    kmer_sizes,
                )
            ),
        ),
    ]

    for k in kmer_sizes:
        focal_row = summary_table[
            summary_table[
                "kmer_size"
            ].eq(k)
            &
            summary_table[
                "region"
            ].eq(
                "focal_codon_overlapping_kmers"
            )
        ].iloc[0]

        qa.extend(
            [
                (
                    f"focal_{k}mer_unique_vs_competitors_fraction",
                    focal_row[
                        "unique_vs_competitors_fraction"
                    ],
                ),
                (
                    f"focal_{k}mer_globally_single_copy_fraction",
                    focal_row[
                        "globally_single_copy_fraction"
                    ],
                ),
            ]
        )

    with (
        out
        / "phase8f_kmer_mappability_QA_v01.tsv"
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
        "\nK-mer mappability summary:"
    )
    print(
        summary_table.to_string(
            index=False
        )
    )

    print(
        "\n[DONE] Candidate k-mer "
        "mappability analysis completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
