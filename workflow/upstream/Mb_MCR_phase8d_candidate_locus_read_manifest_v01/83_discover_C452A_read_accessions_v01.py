#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import pandas as pd


TEXT_SUFFIXES = {
    ".tsv",
    ".csv",
    ".txt",
    ".tab",
    ".list",
    ".manifest",
}

ACCESSION_PATTERNS = {
    "run": re.compile(
        r"\b(?:ERR|SRR|DRR|CRR)\d+\b"
    ),
    "study": re.compile(
        r"\b(?:ERP|SRP|DRP|CRP)\d+\b"
    ),
    "project": re.compile(
        r"\bPRJ(?:EB|NA|DB|CA)\d+\b"
    ),
    "biosample": re.compile(
        r"\b(?:SAMN|SAMEA|SAMD)\d+\b"
    ),
    "assembly": re.compile(
        r"\bGC[AF]_\d+\.\d+\b"
    ),
}


def candidate_tokens(
    row: pd.Series,
) -> set[str]:
    tokens = {
        str(
            row["analysis_id"]
        ).strip(),
        str(
            row["haplotype_id"]
        ).strip(),
    }

    analysis_id = str(
        row["analysis_id"]
    )

    for match in re.finditer(
        r"GC[AF]_\d+\.\d+",
        analysis_id,
    ):
        tokens.add(
            match.group(0)
        )

    for column in (
        "data_source",
        "source_group",
        "GTDB_species",
    ):
        if column in row.index:
            value = str(
                row[column]
            ).strip()

            if value:
                tokens.add(value)

    return {
        token
        for token in tokens
        if len(token) >= 4
    }


def extract_accessions(
    text: str,
) -> dict[str, list[str]]:
    return {
        category: sorted(
            set(
                pattern.findall(text)
            )
        )
        for category, pattern
        in ACCESSION_PATTERNS.items()
    }


def search_metadata_file(
    path: Path,
    token_to_candidates: dict[
        str,
        set[str],
    ],
) -> list[dict]:
    hits = []

    try:
        size = path.stat().st_size
    except OSError:
        return hits

    if size > 250_000_000:
        return hits

    try:
        with path.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as handle:
            for line_number, line in enumerate(
                handle,
                start=1,
            ):
                matched_tokens = [
                    token
                    for token
                    in token_to_candidates
                    if token in line
                ]

                if not matched_tokens:
                    continue

                candidates = sorted(
                    {
                        candidate
                        for token in matched_tokens
                        for candidate
                        in token_to_candidates[
                            token
                        ]
                    }
                )

                accessions = (
                    extract_accessions(
                        line
                    )
                )

                for candidate in candidates:
                    hits.append(
                        {
                            "analysis_id": candidate,
                            "metadata_file": str(
                                path
                            ),
                            "line_number": (
                                line_number
                            ),
                            "matched_tokens": (
                                ";".join(
                                    sorted(
                                        matched_tokens
                                    )
                                )
                            ),
                            "run_accessions": (
                                ";".join(
                                    accessions[
                                        "run"
                                    ]
                                )
                            ),
                            "study_accessions": (
                                ";".join(
                                    accessions[
                                        "study"
                                    ]
                                )
                            ),
                            "project_accessions": (
                                ";".join(
                                    accessions[
                                        "project"
                                    ]
                                )
                            ),
                            "biosample_accessions": (
                                ";".join(
                                    accessions[
                                        "biosample"
                                    ]
                                )
                            ),
                            "assembly_accessions": (
                                ";".join(
                                    accessions[
                                        "assembly"
                                    ]
                                )
                            ),
                            "raw_line": (
                                line.rstrip(
                                    "\n\r"
                                )[:10000]
                            ),
                        }
                    )

    except Exception:
        return hits

    return hits


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--pangenome-root",
    )
    parser.add_argument(
        "--search-root",
        action="append",
        default=[],
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    candidate_path = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "01_tables"
        / "C452A_candidate_contig_boundary_corrected_v01.tsv"
    )

    if not candidate_path.is_file():
        raise SystemExit(
            f"Candidate table missing: {candidate_path}"
        )

    candidates = pd.read_csv(
        candidate_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    roots = [
        analysis / "01_manifest",
        analysis / "08_quality_taxonomy",
    ]

    if args.pangenome_root:
        pangenome = Path(
            args.pangenome_root
        ).expanduser().resolve()

        roots.extend(
            [
                pangenome
                / "01_metadata",
                pangenome
                / "04_qc"
                / "global_v13_exact_dedup",
            ]
        )

    roots.extend(
        Path(root).expanduser().resolve()
        for root in args.search_root
    )

    roots = [
        root
        for root in dict.fromkeys(
            roots
        )
        if root.is_dir()
    ]

    token_to_candidates: dict[
        str,
        set[str],
    ] = {}

    for _, row in candidates.iterrows():
        analysis_id = row["analysis_id"]

        for token in candidate_tokens(
            row
        ):
            token_to_candidates.setdefault(
                token,
                set(),
            ).add(analysis_id)

    metadata_files = []

    for root in roots:
        for path in root.rglob("*"):
            if not path.is_file():
                continue

            if (
                path.suffix.lower()
                in TEXT_SUFFIXES
                or any(
                    token in path.name.lower()
                    for token in (
                        "manifest",
                        "metadata",
                        "batch",
                        "map",
                    )
                )
            ):
                metadata_files.append(
                    path
                )

    metadata_files = sorted(
        set(metadata_files)
    )

    hits = []

    for ordinal, path in enumerate(
        metadata_files,
        start=1,
    ):
        hits.extend(
            search_metadata_file(
                path=path,
                token_to_candidates=(
                    token_to_candidates
                ),
            )
        )

        if (
            ordinal % 500 == 0
            or ordinal
            == len(metadata_files)
        ):
            print(
                f"[INFO] Metadata files searched: "
                f"{ordinal}/{len(metadata_files)}"
            )

    out = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "03_read_manifest"
    )
    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    hit_table = pd.DataFrame(
        hits,
        columns=[
            "analysis_id",
            "metadata_file",
            "line_number",
            "matched_tokens",
            "run_accessions",
            "study_accessions",
            "project_accessions",
            "biosample_accessions",
            "assembly_accessions",
            "raw_line",
        ],
    )

    hit_table.to_csv(
        out
        / "C452A_candidate_metadata_hits_v01.tsv",
        sep="\t",
        index=False,
    )

    accession_rows = []

    for _, candidate in candidates.iterrows():
        analysis_id = candidate[
            "analysis_id"
        ]
        subset = hit_table[
            hit_table[
                "analysis_id"
            ].eq(analysis_id)
        ]

        extracted = {
            category: sorted(
                {
                    value
                    for values in subset[
                        column
                    ]
                    for value in str(
                        values
                    ).split(";")
                    if value
                }
            )
            for category, column in {
                "run": "run_accessions",
                "study": (
                    "study_accessions"
                ),
                "project": (
                    "project_accessions"
                ),
                "biosample": (
                    "biosample_accessions"
                ),
                "assembly": (
                    "assembly_accessions"
                ),
            }.items()
        }

        run_count = len(
            extracted["run"]
        )

        if run_count == 1:
            status = "READY_SINGLE_RUN"
        elif run_count > 1:
            status = (
                "AMBIGUOUS_MULTIPLE_RUNS"
            )
        else:
            status = (
                "NO_RUN_ACCESSION_FOUND"
            )

        accession_rows.append(
            {
                "evidence_level": candidate[
                    "evidence_level"
                ],
                "haplotype_id": candidate[
                    "haplotype_id"
                ],
                "analysis_id": analysis_id,
                "cluster_id": candidate[
                    "cluster_id"
                ],
                "data_source": candidate[
                    "data_source"
                ],
                "source_group": candidate[
                    "source_group"
                ],
                "metadata_hit_count": len(
                    subset
                ),
                "run_accession_count": (
                    run_count
                ),
                "run_accessions": ";".join(
                    extracted["run"]
                ),
                "study_accessions": ";".join(
                    extracted["study"]
                ),
                "project_accessions": ";".join(
                    extracted["project"]
                ),
                "biosample_accessions": ";".join(
                    extracted[
                        "biosample"
                    ]
                ),
                "assembly_accessions": ";".join(
                    extracted[
                        "assembly"
                    ]
                ),
                "read_validation_status": (
                    status
                ),
                "reference_contig_fasta": (
                    str(
                        analysis
                        / "14_C452A_candidate_locus_validation"
                        / "02_sequences"
                        / "C452A_candidate_full_contigs_v01.fna"
                    )
                ),
                "allele_window_fasta": (
                    str(
                        analysis
                        / "14_C452A_candidate_locus_validation"
                        / "02_sequences"
                        / "C452A_candidate_183nt_allele_windows_v01.fna"
                    )
                ),
            }
        )

    accessions = pd.DataFrame(
        accession_rows
    ).sort_values(
        [
            "evidence_level",
            "haplotype_id",
        ]
    )

    accessions.to_csv(
        out
        / "C452A_raw_read_validation_manifest_template_v01.tsv",
        sep="\t",
        index=False,
    )

    search_inventory = pd.DataFrame(
        {
            "search_root": [
                str(root)
                for root in roots
            ]
        }
    )
    search_inventory.to_csv(
        out
        / "C452A_metadata_search_roots_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = [
        (
            "candidate_genomes",
            len(candidates),
        ),
        (
            "metadata_search_roots",
            len(roots),
        ),
        (
            "metadata_files_searched",
            len(metadata_files),
        ),
        (
            "metadata_hits",
            len(hit_table),
        ),
        (
            "candidates_with_single_run_accession",
            int(
                accessions[
                    "read_validation_status"
                ].eq(
                    "READY_SINGLE_RUN"
                ).sum()
            ),
        ),
        (
            "candidates_with_multiple_run_accessions",
            int(
                accessions[
                    "read_validation_status"
                ].eq(
                    "AMBIGUOUS_MULTIPLE_RUNS"
                ).sum()
            ),
        ),
        (
            "candidates_without_run_accession",
            int(
                accessions[
                    "read_validation_status"
                ].eq(
                    "NO_RUN_ACCESSION_FOUND"
                ).sum()
            ),
        ),
    ]

    with (
        out
        / "phase8d_read_manifest_QA_summary_v01.tsv"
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
        "\nRead-validation manifest:"
    )
    print(
        accessions[
            [
                "evidence_level",
                "haplotype_id",
                "analysis_id",
                "run_accessions",
                "project_accessions",
                "assembly_accessions",
                "read_validation_status",
            ]
        ].to_string(index=False)
    )

    print(
        "\n[DONE] Candidate read-accession "
        "manifest was prepared."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
