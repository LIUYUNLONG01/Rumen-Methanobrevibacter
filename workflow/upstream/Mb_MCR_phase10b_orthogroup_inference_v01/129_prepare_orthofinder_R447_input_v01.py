#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
from Bio import SeqIO


EXPECTED_GENOMES = 447
EXPECTED_PROTEINS = 701799
EXPECTED_SHORT_LT50 = 27574


def sha256_file(
    path: Path,
) -> str:
    digest = hashlib.sha256()

    with path.open(
        "rb"
    ) as handle:
        while True:
            block = handle.read(
                1024 * 1024
            )

            if not block:
                break

            digest.update(
                block
            )

    return digest.hexdigest()


def inspect_proteome(
    record: dict[str, str],
) -> tuple[
    dict[str, object],
    list[tuple[str, str, int]],
]:
    analysis_id = record[
        "analysis_id"
    ]
    source = Path(
        record[
            "cohort_proteome_path"
        ]
    )

    if not source.is_file():
        raise RuntimeError(
            f"Proteome missing: {source}"
        )

    protein_count = 0
    short_records = []
    duplicate_ids = 0
    seen: set[str] = set()

    with source.open(
        "r",
        encoding="utf-8",
        errors="replace",
    ) as handle:
        for sequence in SeqIO.parse(
            handle,
            "fasta",
        ):
            protein_count += 1

            if sequence.id in seen:
                duplicate_ids += 1
            else:
                seen.add(
                    sequence.id
                )

            length = len(
                sequence.seq
            )

            if length < 50:
                short_records.append(
                    (
                        analysis_id,
                        sequence.id,
                        length,
                    )
                )

    return (
        {
            "analysis_id": analysis_id,
            "cluster_id": record[
                "cluster_id"
            ],
            "source_proteome": str(
                source
            ),
            "source_size_bytes": (
                source.stat().st_size
            ),
            "protein_count": (
                protein_count
            ),
            "proteins_lt50aa": (
                len(
                    short_records
                )
            ),
            "duplicate_protein_ids": (
                duplicate_ids
            ),
            "sha256": sha256_file(
                source
            ),
        },
        short_records,
    )


def atomic_symlink(
    source: Path,
    destination: Path,
) -> None:
    destination.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    if destination.is_symlink():
        if destination.resolve() == source.resolve():
            return
        destination.unlink()

    elif destination.exists():
        raise RuntimeError(
            f"Unexpected existing input path: "
            f"{destination}"
        )

    temporary = destination.with_name(
        destination.name
        + ".tmp"
    )

    if temporary.exists() or temporary.is_symlink():
        temporary.unlink()

    os.symlink(
        source.resolve(),
        temporary,
    )
    temporary.replace(
        destination
    )


def write_metrics(
    path: Path,
    metrics: list[
        tuple[str, object]
    ],
) -> None:
    with path.open(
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
        writer.writerows(
            metrics
        )


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--analysis-dir",
        required=True,
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
    )

    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()

    manifest_path = (
        analysis
        / "20_rumen_pangenome"
        / "00_manifest"
        / "R447_ALL_TARGET_manifest_v01.tsv"
    )
    phase10a_qa_path = (
        analysis
        / "20_rumen_pangenome"
        / "02_audit"
        / "phase10a_rumen_pangenome_input_QA_v01.tsv"
    )

    for path in (
        manifest_path,
        phase10a_qa_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required Phase 10A input missing: "
                f"{path}"
            )

    manifest = pd.read_csv(
        manifest_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    phase10a_qa = pd.read_csv(
        phase10a_qa_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    required_columns = {
        "analysis_id",
        "cluster_id",
        "cohort_proteome_path",
        "checkm2_quality_tier",
        "checkm2_completeness",
        "checkm2_contamination",
    }

    missing = (
        required_columns
        - set(
            manifest.columns
        )
    )

    if missing:
        raise SystemExit(
            "R447 manifest is missing columns: "
            + ", ".join(
                sorted(
                    missing
                )
            )
        )

    if len(manifest) != EXPECTED_GENOMES:
        raise SystemExit(
            f"Expected {EXPECTED_GENOMES} proteomes; "
            f"observed {len(manifest)}"
        )

    if manifest[
        "analysis_id"
    ].duplicated().any():
        raise SystemExit(
            "R447 analysis IDs are not unique"
        )

    qa_map = dict(
        zip(
            phase10a_qa[
                "metric"
            ],
            phase10a_qa[
                "value"
            ],
        )
    )

    if int(
        qa_map[
            "total_target_proteins"
        ]
    ) != EXPECTED_PROTEINS:
        raise SystemExit(
            "Phase 10A protein total differs from "
            f"{EXPECTED_PROTEINS}"
        )

    output_root = (
        analysis
        / "20_rumen_pangenome"
        / "04_orthogroups"
    )
    input_dir = (
        output_root
        / "00_inputs"
        / "R447_ALL_TARGET_proteomes_v01"
    )
    qa_dir = (
        output_root
        / "00_input_QA"
    )

    input_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    qa_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    records = manifest.to_dict(
        orient="records"
    )

    with ThreadPoolExecutor(
        max_workers=max(
            1,
            args.threads,
        )
    ) as executor:
        inspected = list(
            executor.map(
                inspect_proteome,
                records,
            )
        )

    audit_rows = []
    short_rows = []

    for audit, short in inspected:
        audit_rows.append(
            audit
        )
        short_rows.extend(
            short
        )

    audit = pd.DataFrame(
        audit_rows
    ).sort_values(
        "analysis_id"
    )

    total_proteins = int(
        audit[
            "protein_count"
        ].sum()
    )
    total_short = int(
        audit[
            "proteins_lt50aa"
        ].sum()
    )
    duplicate_ids = int(
        audit[
            "duplicate_protein_ids"
        ].sum()
    )

    if total_proteins != EXPECTED_PROTEINS:
        raise SystemExit(
            f"Input proteome total changed: "
            f"expected={EXPECTED_PROTEINS}; "
            f"observed={total_proteins}"
        )

    if total_short != EXPECTED_SHORT_LT50:
        raise SystemExit(
            f"Short-protein total changed: "
            f"expected={EXPECTED_SHORT_LT50}; "
            f"observed={total_short}"
        )

    if duplicate_ids != 0:
        raise SystemExit(
            "Within-proteome duplicate protein IDs "
            "were detected"
        )

    for _, row in audit.iterrows():
        source = Path(
            row[
                "source_proteome"
            ]
        )
        destination = (
            input_dir
            / f"{row['analysis_id']}.faa"
        )
        atomic_symlink(
            source,
            destination,
        )

    staged = sorted(
        input_dir.glob(
            "*.faa"
        )
    )

    if len(staged) != EXPECTED_GENOMES:
        raise SystemExit(
            f"Expected {EXPECTED_GENOMES} staged FAA "
            f"files; observed {len(staged)}"
        )

    audit[
        "orthofinder_input_path"
    ] = audit[
        "analysis_id"
    ].map(
        lambda identifier: str(
            input_dir
            / f"{identifier}.faa"
        )
    )

    audit.to_csv(
        qa_dir
        / "orthofinder_input_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    with gzip.open(
        qa_dir
        / "short_proteins_lt50aa_registry_v01.tsv.gz",
        "wt",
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
                "analysis_id",
                "protein_id",
                "length_aa",
            ]
        )
        writer.writerows(
            short_rows
        )

    fingerprint = hashlib.sha256()

    for _, row in audit.sort_values(
        "analysis_id"
    ).iterrows():
        fingerprint.update(
            (
                f"{row['analysis_id']}\t"
                f"{row['protein_count']}\t"
                f"{row['sha256']}\n"
            ).encode(
                "utf-8"
            )
        )

    metrics = [
        (
            "input_proteomes",
            len(
                audit
            ),
        ),
        (
            "input_ANI99_clusters",
            manifest[
                "cluster_id"
            ].nunique(),
        ),
        (
            "input_proteins",
            total_proteins,
        ),
        (
            "proteins_lt50aa",
            total_short,
        ),
        (
            "proteins_lt50aa_fraction",
            total_short
            / total_proteins,
        ),
        (
            "within_proteome_duplicate_IDs",
            duplicate_ids,
        ),
        (
            "staged_FAA_files",
            len(
                staged
            ),
        ),
        (
            "input_set_SHA256",
            fingerprint.hexdigest(),
        ),
        (
            "short_proteins_retained",
            True,
        ),
        (
            "minimum_length_filter_applied",
            False,
        ),
    ]

    write_metrics(
        qa_dir
        / "phase10b_orthofinder_input_QA_v01.tsv",
        metrics,
    )

    rationale = """# Protein-length handling v01

The primary orthogroup universe retains all 701,799 valid
Prodigal proteins, including 27,574 proteins shorter than 50 aa
(3.93%).

No arbitrary minimum-length filter is applied before OrthoFinder,
because genuine archaeal small proteins would otherwise be
irreversibly deleted. Short proteins are tracked in a separate
registry. After orthogroup inference, families dominated by short,
unannotated proteins will be flagged and tested in a sensitivity
analysis rather than being treated as high-confidence functional
modules.
"""

    (
        qa_dir
        / "protein_length_handling_v01.md"
    ).write_text(
        rationale,
        encoding="utf-8",
    )

    print(
        "Phase 10B input QA:"
    )

    for metric, value in metrics:
        print(
            f"{metric}: {value}"
        )

    print(
        "\n[DONE] OrthoFinder input directory "
        "was frozen."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(
        main()
    )
