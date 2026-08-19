#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd


CIGAR_PATTERN = re.compile(
    r"(\d+)([MIDNSHP=X])"
)


def open_text(path: Path):
    if path.name.lower().endswith(
        ".gz"
    ):
        return gzip.open(
            path,
            "rt",
            encoding="utf-8",
            errors="replace",
        )

    return path.open(
        "r",
        encoding="utf-8",
        errors="replace",
    )


def tag_value(
    fields: list[str],
    prefix: str,
) -> int | None:
    for field in fields[11:]:
        if field.startswith(prefix):
            return int(
                field.split(
                    ":",
                    2,
                )[2]
            )

    return None


def alignment_denominator(
    cigar: str,
) -> int:
    denominator = 0

    for length_text, operation in (
        CIGAR_PATTERN.findall(cigar)
    ):
        length = int(length_text)

        if operation in {
            "M",
            "I",
            "D",
            "=",
            "X",
        }:
            denominator += length

    return denominator


def decode_alignment(
    position_1based: int,
    cigar: str,
    sequence: str,
    qualities: str,
) -> dict[int, tuple[str, int]]:
    reference_position = (
        position_1based
    )
    query_position = 0
    mapping = {}

    for length_text, operation in (
        CIGAR_PATTERN.findall(cigar)
    ):
        length = int(length_text)

        if operation in {
            "M",
            "=",
            "X",
        }:
            for offset in range(length):
                query_index = (
                    query_position
                    + offset
                )

                if query_index >= len(
                    sequence
                ):
                    break

                quality = (
                    ord(
                        qualities[
                            query_index
                        ]
                    )
                    - 33
                    if (
                        qualities != "*"
                        and query_index
                        < len(qualities)
                    )
                    else 0
                )

                mapping[
                    reference_position
                    + offset
                ] = (
                    sequence[
                        query_index
                    ].upper(),
                    quality,
                )

            reference_position += length
            query_position += length

        elif operation in {
            "I",
            "S",
        }:
            query_position += length

        elif operation in {
            "D",
            "N",
        }:
            reference_position += length

        elif operation in {
            "H",
            "P",
        }:
            continue

    return mapping


def mate_key(flag: int) -> str:
    if flag & 64:
        return "R1"

    if flag & 128:
        return "R2"

    return "SINGLE"


def class_rank(
    candidate_score: int | None,
    alternative_score: int | None,
    margin: int,
) -> str:
    if candidate_score is None:
        return "CANDIDATE_NOT_ALIGNED"

    if alternative_score is None:
        return "CANDIDATE_ONLY"

    delta = (
        candidate_score
        - alternative_score
    )

    if delta >= margin:
        return "CANDIDATE_UNIQUE_BEST"

    if delta > 0:
        return "CANDIDATE_WEAK_BEST"

    if delta == 0:
        return "TIED_BEST"

    return "COMPETITOR_BEST"


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--score-margin",
        type=int,
        default=10,
    )
    parser.add_argument(
        "--minimum-alignment-identity",
        type=float,
        default=0.90,
    )
    parser.add_argument(
        "--minimum-base-quality",
        type=int,
        default=20,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    manifest_path = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "00_inputs"
        / "Methanobrevibacter_McrA_contig_competition_manifest_v01.tsv"
    )
    metadata_path = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "00_inputs"
        / "A_candidate_competition_metadata_v01.tsv"
    )
    remap_dir = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "01_competitive_remap"
        / "01_sam"
    )

    sam_paths = [
        remap_dir
        / "ERR3525315_competitive_paired_v01.sam.gz",
        remap_dir
        / "ERR3525315_competitive_single_v01.sam.gz",
    ]
    sam_paths = [
        path
        for path in sam_paths
        if path.is_file()
        and path.stat().st_size > 0
    ]

    for path in (
        manifest_path,
        metadata_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    if not sam_paths:
        raise SystemExit(
            "No competitive-remapping SAM file "
            "was found"
        )

    manifest = pd.read_csv(
        manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    ).set_index(
        "reference_id",
        drop=False,
    )
    metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(metadata) != 1:
        raise SystemExit(
            "Expected one A-candidate metadata row"
        )

    metadata = metadata.iloc[0]
    candidate_ref = (
        metadata[
            "competition_reference_id"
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
    expected_variant = (
        metadata[
            "variant_genomic_codon"
        ]
    )
    expected_canonical = (
        metadata[
            "canonical_genomic_codon"
        ]
    )

    # qname -> ref -> mate -> best alignment details
    scores = defaultdict(
        lambda: defaultdict(dict)
    )
    focal_observations = defaultdict(
        list
    )

    alignment_rows_seen = 0
    alignment_rows_retained = 0

    for sam_path in sam_paths:
        with open_text(
            sam_path
        ) as handle:
            for line in handle:
                if (
                    not line
                    or line.startswith("@")
                ):
                    continue

                fields = line.rstrip(
                    "\n"
                ).split("\t")

                if len(fields) < 11:
                    continue

                alignment_rows_seen += 1

                qname = fields[0]
                flag = int(fields[1])
                reference = fields[2]
                position = int(fields[3])
                mapq = int(fields[4])
                cigar = fields[5]
                sequence = fields[9]
                qualities = fields[10]

                if (
                    flag & 4
                    or flag & 2048
                    or reference == "*"
                    or cigar == "*"
                ):
                    continue

                denominator = (
                    alignment_denominator(
                        cigar
                    )
                )
                nm = tag_value(
                    fields,
                    "NM:i:",
                )
                alignment_score = tag_value(
                    fields,
                    "AS:i:",
                )

                if (
                    denominator <= 0
                    or nm is None
                ):
                    continue

                identity = (
                    1.0
                    - nm
                    / denominator
                )

                if (
                    identity
                    < args.minimum_alignment_identity
                ):
                    continue

                if alignment_score is None:
                    alignment_score = (
                        denominator - nm
                    )

                alignment_rows_retained += 1
                mate = mate_key(flag)

                current = scores[
                    qname
                ][reference].get(
                    mate
                )

                record = {
                    "alignment_score": (
                        alignment_score
                    ),
                    "identity": identity,
                    "mapq": mapq,
                    "flag": flag,
                    "position": position,
                    "cigar": cigar,
                }

                if (
                    current is None
                    or (
                        alignment_score,
                        identity,
                        mapq,
                    )
                    > (
                        current[
                            "alignment_score"
                        ],
                        current[
                            "identity"
                        ],
                        current[
                            "mapq"
                        ],
                    )
                ):
                    scores[
                        qname
                    ][reference][
                        mate
                    ] = record

                if reference == candidate_ref:
                    mapping = (
                        decode_alignment(
                            position_1based=(
                                position
                            ),
                            cigar=cigar,
                            sequence=sequence,
                            qualities=qualities,
                        )
                    )

                    positions = list(
                        range(
                            codon_start,
                            codon_end + 1,
                        )
                    )

                    if all(
                        focal in mapping
                        for focal in positions
                    ):
                        bases = []
                        base_qualities = []

                        for focal in positions:
                            base, quality = (
                                mapping[focal]
                            )
                            bases.append(base)
                            base_qualities.append(
                                quality
                            )

                        if min(
                            base_qualities
                        ) >= (
                            args.minimum_base_quality
                        ):
                            codon = "".join(
                                bases
                            )

                            if set(codon) <= {
                                "A",
                                "C",
                                "G",
                                "T",
                            }:
                                focal_observations[
                                    qname
                                ].append(
                                    {
                                        "codon": codon,
                                        "mate": mate,
                                        "alignment_score": (
                                            alignment_score
                                        ),
                                        "identity": (
                                            identity
                                        ),
                                        "mapq": mapq,
                                    }
                                )

    assignment_rows = []
    focal_rows = []
    alternative_counter = Counter()

    for qname, reference_scores in (
        scores.items()
    ):
        template_scores = {}

        for reference, mate_records in (
            reference_scores.items()
        ):
            template_scores[
                reference
            ] = sum(
                record[
                    "alignment_score"
                ]
                for record
                in mate_records.values()
            )

        candidate_score = (
            template_scores.get(
                candidate_ref
            )
        )
        alternatives = [
            (
                reference,
                score,
            )
            for reference, score
            in template_scores.items()
            if reference
            != candidate_ref
        ]
        alternatives.sort(
            key=lambda item: (
                -item[1],
                item[0],
            )
        )

        if alternatives:
            best_alt_ref = (
                alternatives[0][0]
            )
            best_alt_score = (
                alternatives[0][1]
            )
            best_alt_class = (
                manifest.loc[
                    best_alt_ref,
                    "mcr_classes",
                ]
                if best_alt_ref
                in manifest.index
                else ""
            )
            alternative_counter[
                best_alt_ref
            ] += 1
        else:
            best_alt_ref = ""
            best_alt_score = None
            best_alt_class = ""

        assignment = class_rank(
            candidate_score=(
                candidate_score
            ),
            alternative_score=(
                best_alt_score
            ),
            margin=args.score_margin,
        )

        score_delta = (
            candidate_score
            - best_alt_score
            if (
                candidate_score
                is not None
                and best_alt_score
                is not None
            )
            else ""
        )

        candidate_mates = (
            len(
                reference_scores.get(
                    candidate_ref,
                    {},
                )
            )
        )

        assignment_rows.append(
            {
                "template_id": qname,
                "candidate_score": (
                    candidate_score
                    if candidate_score
                    is not None
                    else ""
                ),
                "candidate_aligned_mates": (
                    candidate_mates
                ),
                "best_alternative_reference": (
                    best_alt_ref
                ),
                "best_alternative_score": (
                    best_alt_score
                    if best_alt_score
                    is not None
                    else ""
                ),
                "candidate_minus_alternative_score": (
                    score_delta
                ),
                "best_alternative_mcr_class": (
                    best_alt_class
                ),
                "competitive_assignment": (
                    assignment
                ),
                "aligned_reference_count": (
                    len(
                        template_scores
                    )
                ),
            }
        )

        observations = (
            focal_observations.get(
                qname,
                []
            )
        )

        if observations:
            observed_codons = {
                record["codon"]
                for record in observations
            }

            if len(
                observed_codons
            ) == 1:
                focal_codon = next(
                    iter(
                        observed_codons
                    )
                )
                focal_conflict = False
            else:
                focal_codon = ";".join(
                    sorted(
                        observed_codons
                    )
                )
                focal_conflict = True

            focal_rows.append(
                {
                    "template_id": (
                        qname
                    ),
                    "candidate_focal_codon": (
                        focal_codon
                    ),
                    "focal_codon_conflict": (
                        focal_conflict
                    ),
                    "supports_variant_AGC": (
                        not focal_conflict
                        and focal_codon
                        == expected_variant
                    ),
                    "supports_canonical_ACA": (
                        not focal_conflict
                        and focal_codon
                        == expected_canonical
                    ),
                    "candidate_score": (
                        candidate_score
                        if candidate_score
                        is not None
                        else ""
                    ),
                    "best_alternative_reference": (
                        best_alt_ref
                    ),
                    "best_alternative_score": (
                        best_alt_score
                        if best_alt_score
                        is not None
                        else ""
                    ),
                    "candidate_minus_alternative_score": (
                        score_delta
                    ),
                    "best_alternative_mcr_class": (
                        best_alt_class
                    ),
                    "competitive_assignment": (
                        assignment
                    ),
                    "candidate_focal_alignment_count": (
                        len(
                            observations
                        )
                    ),
                    "candidate_focal_mates": (
                        ";".join(
                            sorted(
                                {
                                    record[
                                        "mate"
                                    ]
                                    for record
                                    in observations
                                }
                            )
                        )
                    ),
                    "minimum_candidate_focal_identity": (
                        min(
                            record[
                                "identity"
                            ]
                            for record
                            in observations
                        )
                    ),
                    "minimum_candidate_focal_MAPQ": (
                        min(
                            record[
                                "mapq"
                            ]
                            for record
                            in observations
                        )
                    ),
                }
            )

    assignments = pd.DataFrame(
        assignment_rows
    )
    focal = pd.DataFrame(
        focal_rows
    )

    out = (
        analysis
        / "17_competitive_McrA_contig_QA"
        / "02_results"
    )
    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    assignments.to_csv(
        out
        / "ERR3525315_template_competitive_assignments_v01.tsv",
        sep="\t",
        index=False,
    )
    focal.to_csv(
        out
        / "ERR3525315_focal_template_competitive_assignments_v01.tsv",
        sep="\t",
        index=False,
    )

    competitor_rows = []

    for reference, count in (
        alternative_counter.most_common()
    ):
        if reference not in manifest.index:
            continue

        row = manifest.loc[
            reference
        ]

        competitor_rows.append(
            {
                "reference_id": (
                    reference
                ),
                "times_best_alternative": (
                    count
                ),
                "mcr_classes": row[
                    "mcr_classes"
                ],
                "haplotype_ids": row[
                    "haplotype_ids"
                ],
                "analysis_ids": row[
                    "analysis_ids"
                ],
                "ANI99_clusters": row[
                    "ANI99_clusters"
                ],
                "GTDB_species": row[
                    "GTDB_species"
                ],
                "reference_length_bp": row[
                    "reference_length_bp"
                ],
            }
        )

    pd.DataFrame(
        competitor_rows
    ).to_csv(
        out
        / "ERR3525315_best_alternative_competitors_v01.tsv",
        sep="\t",
        index=False,
    )

    assignment_counts = Counter(
        assignments[
            "competitive_assignment"
        ]
    )
    focal_assignment_counts = Counter(
        focal[
            "competitive_assignment"
        ]
        if not focal.empty
        else []
    )

    focal_variant = (
        focal[
            focal[
                "supports_variant_AGC"
            ].astype(bool)
        ]
        if not focal.empty
        else focal
    )

    qa = [
        (
            "SAM_alignment_rows_seen",
            alignment_rows_seen,
        ),
        (
            "SAM_alignment_rows_retained_identity_ge_threshold",
            alignment_rows_retained,
        ),
        (
            "read_templates_with_any_panel_alignment",
            len(assignments),
        ),
        (
            "candidate_unique_best_templates_margin_ge_10",
            assignment_counts[
                "CANDIDATE_UNIQUE_BEST"
            ],
        ),
        (
            "candidate_weak_best_templates",
            assignment_counts[
                "CANDIDATE_WEAK_BEST"
            ],
        ),
        (
            "candidate_tied_best_templates",
            assignment_counts[
                "TIED_BEST"
            ],
        ),
        (
            "competitor_best_templates",
            assignment_counts[
                "COMPETITOR_BEST"
            ],
        ),
        (
            "candidate_only_templates",
            assignment_counts[
                "CANDIDATE_ONLY"
            ],
        ),
        (
            "focal_codon_templates",
            len(focal),
        ),
        (
            "focal_variant_AGC_templates",
            int(
                focal[
                    "supports_variant_AGC"
                ].astype(bool).sum()
            )
            if not focal.empty
            else 0,
        ),
        (
            "focal_canonical_ACA_templates",
            int(
                focal[
                    "supports_canonical_ACA"
                ].astype(bool).sum()
            )
            if not focal.empty
            else 0,
        ),
        (
            "focal_conflicting_codon_templates",
            int(
                focal[
                    "focal_codon_conflict"
                ].astype(bool).sum()
            )
            if not focal.empty
            else 0,
        ),
        (
            "focal_candidate_unique_best_margin_ge_10",
            focal_assignment_counts[
                "CANDIDATE_UNIQUE_BEST"
            ],
        ),
        (
            "focal_candidate_weak_best",
            focal_assignment_counts[
                "CANDIDATE_WEAK_BEST"
            ],
        ),
        (
            "focal_tied_best",
            focal_assignment_counts[
                "TIED_BEST"
            ],
        ),
        (
            "focal_competitor_best",
            focal_assignment_counts[
                "COMPETITOR_BEST"
            ],
        ),
        (
            "focal_variant_unique_best_fraction",
            (
                int(
                    focal_variant[
                        "competitive_assignment"
                    ].eq(
                        "CANDIDATE_UNIQUE_BEST"
                    ).sum()
                )
                / len(focal_variant)
                if len(focal_variant)
                else ""
            ),
        ),
        (
            "score_margin_threshold",
            args.score_margin,
        ),
        (
            "minimum_alignment_identity",
            args.minimum_alignment_identity,
        ),
        (
            "minimum_base_quality",
            args.minimum_base_quality,
        ),
    ]

    with (
        out
        / "phase8f_competitive_remap_QA_v01.tsv"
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
        "\nFocal competitive assignments:"
    )

    if not focal.empty:
        print(
            focal[
                [
                    "template_id",
                    "candidate_focal_codon",
                    "candidate_score",
                    "best_alternative_reference",
                    "best_alternative_score",
                    "candidate_minus_alternative_score",
                    "best_alternative_mcr_class",
                    "competitive_assignment",
                ]
            ].to_string(
                index=False
            )
        )

    print(
        "\n[DONE] Competitive-remapping "
        "assignments completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
