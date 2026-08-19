#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(
            path,
            "rt",
            encoding="utf-8",
        )

    return path.open(
        "r",
        encoding="utf-8",
    )


def find_chunk_msa(chunk_dir: Path) -> Path:
    candidates = []

    for path in chunk_dir.rglob("*"):
        if not path.is_file():
            continue

        lower = path.name.lower()

        if (
            "ar53" in lower
            and "user_msa" in lower
            and (
                lower.endswith(".fasta")
                or lower.endswith(".fasta.gz")
                or lower.endswith(".faa")
                or lower.endswith(".faa.gz")
                or lower.endswith(".fa")
                or lower.endswith(".fa.gz")
            )
        ):
            candidates.append(path)

    candidates = sorted(set(candidates))

    if len(candidates) != 1:
        raise RuntimeError(
            f"Expected one ar53 user MSA in {chunk_dir}; "
            f"observed {len(candidates)}: {candidates}"
        )

    return candidates[0]


def record_aliases(value: str) -> set[str]:
    aliases = {value, Path(value).name}

    for prefix in ("GB_", "RS_"):
        if value.startswith(prefix):
            aliases.add(value[len(prefix):])

    return aliases


def write_fasta(
    records: list[SeqRecord],
    path: Path,
) -> None:
    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        SeqIO.write(
            records,
            handle,
            "fasta",
        )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--pangenome-root", required=True)
    args = parser.parse_args()

    analysis = Path(
        args.analysis_dir
    ).expanduser().resolve()
    pangenome_root = Path(
        args.pangenome_root
    ).expanduser().resolve()

    gtdb_dir = (
        analysis
        / "08_quality_taxonomy"
        / "05_gtdb_integration_v03_authoritative"
    )
    final398_path = (
        gtdb_dir
        / "final398_representatives_direct_authoritative_GTDB_v03.tsv"
    )
    target_reps_path = (
        analysis
        / "09_target_genus"
        / "01_curated_tables"
        / "Methanobrevibacter_ANI99_AF50_146_representatives_v01.tsv"
    )

    for path in (
        final398_path,
        target_reps_path,
    ):
        if not path.is_file():
            raise SystemExit(
                f"Required input missing: {path}"
            )

    out = (
        analysis
        / "09_target_genus"
        / "03_species_tree"
    )
    input_dir = out / "01_inputs"
    input_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    final398 = pd.read_csv(
        final398_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    target_reps = pd.read_csv(
        target_reps_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(final398) != 398:
        raise SystemExit(
            f"Expected 398 representatives; observed {len(final398)}"
        )
    if len(target_reps) != 146:
        raise SystemExit(
            f"Expected 146 target representatives; "
            f"observed {len(target_reps)}"
        )

    if (
        final398[
            "selected_authoritative_user_genome"
        ].eq("").any()
    ):
        raise SystemExit(
            "Some final representatives lack authoritative "
            "GTDB user-genome IDs"
        )

    chunk_root = (
        pangenome_root
        / "03_taxonomy"
        / "global_v13_representatives_gtdb_r232_chunks"
    )

    chunk_dirs = sorted(
        path
        for path in chunk_root.iterdir()
        if (
            path.is_dir()
            and re.fullmatch(
                r"chunk_\d{3}",
                path.name,
            )
        )
    )

    if len(chunk_dirs) != 15:
        raise SystemExit(
            f"Expected 15 authoritative chunks; "
            f"observed {len(chunk_dirs)}"
        )

    user_to_record: dict[str, SeqRecord] = {}
    loaded_record_ids: set[str] = set()
    alignment_lengths = set()
    msa_inventory = []

    for chunk_dir in chunk_dirs:
        msa_path = find_chunk_msa(chunk_dir)
        rows = 0

        with open_text(msa_path) as handle:
            for record in SeqIO.parse(
                handle,
                "fasta",
            ):
                rows += 1
                alignment_lengths.add(
                    len(record.seq)
                )

                if record.id in loaded_record_ids:
                    raise SystemExit(
                        f"Duplicate MSA record ID: {record.id}"
                    )

                loaded_record_ids.add(record.id)

                for alias in record_aliases(
                    record.id
                ):
                    existing = user_to_record.get(alias)

                    if (
                        existing is not None
                        and existing.id != record.id
                    ):
                        raise SystemExit(
                            f"Ambiguous MSA alias {alias}: "
                            f"{existing.id} vs {record.id}"
                        )

                    user_to_record[alias] = record

        msa_inventory.append(
            {
                "chunk_id": chunk_dir.name,
                "msa_path": str(msa_path),
                "sequence_rows": rows,
            }
        )

    if len(alignment_lengths) != 1:
        raise SystemExit(
            f"Authoritative chunk MSAs have multiple "
            f"alignment lengths: {alignment_lengths}"
        )

    alignment_length = next(
        iter(alignment_lengths)
    )

    def lookup_record(user_genome: str) -> SeqRecord:
        candidates = [
            user_genome,
            f"GB_{user_genome}",
            f"RS_{user_genome}",
        ]

        for candidate in candidates:
            if candidate in user_to_record:
                return user_to_record[candidate]

        raise KeyError(user_genome)

    all_records = []
    missing_users = []

    for _, row in final398.iterrows():
        analysis_id = row[
            "final_representative_analysis_id"
        ]
        user_genome = row[
            "selected_authoritative_user_genome"
        ]

        try:
            source_record = lookup_record(
                user_genome
            )
        except KeyError:
            missing_users.append(
                {
                    "analysis_id": analysis_id,
                    "user_genome": user_genome,
                    "chunk_id": row[
                        "authoritative_chunk_id"
                    ],
                }
            )
            continue

        all_records.append(
            SeqRecord(
                seq=source_record.seq,
                id=analysis_id,
                name=analysis_id,
                description=(
                    f"GTDB_user_genome={user_genome} "
                    f"genus={row['genus']} "
                    f"species={row['species'] or 'UNRESOLVED'}"
                ),
            )
        )

    if missing_users:
        pd.DataFrame(
            missing_users
        ).to_csv(
            input_dir
            / "missing_authoritative_MSA_records_v01.tsv",
            sep="\t",
            index=False,
        )
        raise SystemExit(
            f"{len(missing_users)} final representatives "
            "were missing from authoritative ar53 user MSAs"
        )

    if len(all_records) != 398:
        raise SystemExit(
            f"Expected 398 extracted MSA records; "
            f"observed {len(all_records)}"
        )

    all_record_map = {
        record.id: record
        for record in all_records
    }

    target_ids = set(
        target_reps[
            "final_representative_analysis_id"
        ]
    )
    family_ids = set(
        final398.loc[
            final398["family"].eq(
                "Methanobacteriaceae"
            ),
            "final_representative_analysis_id",
        ]
    )

    target_records = [
        all_record_map[analysis_id]
        for analysis_id in sorted(
            target_ids
        )
    ]
    family_records = [
        all_record_map[analysis_id]
        for analysis_id in sorted(
            family_ids
        )
    ]

    if len(target_records) != 146:
        raise SystemExit(
            f"Expected 146 target MSA records; "
            f"observed {len(target_records)}"
        )

    write_fasta(
        sorted(
            all_records,
            key=lambda record: record.id,
        ),
        input_dir
        / "all398_ar53_user_msa_v01.faa",
    )
    write_fasta(
        family_records,
        input_dir
        / "Methanobacteriaceae_ar53_user_msa_v01.faa",
    )
    write_fasta(
        target_records,
        input_dir
        / "Methanobrevibacter146_ar53_user_msa_v01.faa",
    )

    pd.DataFrame(
        msa_inventory
    ).to_csv(
        input_dir
        / "authoritative_ar53_MSA_inventory_v01.tsv",
        sep="\t",
        index=False,
    )

    mapping = final398[
        [
            "cluster_id",
            "final_representative_analysis_id",
            "selected_authoritative_user_genome",
            "authoritative_chunk_id",
            "checkm2_quality_tier",
            "checkm2_completeness",
            "checkm2_contamination",
            "mcr_genome_status",
            "family",
            "genus",
            "species",
        ]
    ].copy()
    mapping.to_csv(
        input_dir
        / "species_tree_tip_metadata_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = pd.DataFrame(
        [
            ("authoritative_chunks", len(chunk_dirs)),
            (
                "authoritative_MSA_records_loaded",
                len(loaded_record_ids),
            ),
            ("alignment_length_aa", alignment_length),
            ("all398_records", len(all_records)),
            (
                "Methanobacteriaceae_records",
                len(family_records),
            ),
            (
                "Methanobrevibacter_records",
                len(target_records),
            ),
            ("missing_records", len(missing_users)),
        ],
        columns=["metric", "value"],
    )
    qa.to_csv(
        input_dir
        / "species_tree_input_QA_v01.tsv",
        sep="\t",
        index=False,
    )

    print(qa.to_string(index=False))
    print(
        "\n[DONE] Authoritative GTDB ar53 user MSAs "
        "were extracted."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
