#!/usr/bin/env python3
"""Build a path-sanitized, integrity-audited Figshare genome release.

The source genome-set directories contain symbolic links. Archives created by
this script always dereference those links, while the metadata release never
exposes host-specific absolute paths.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path


ALL_TABLE = "Methanobrevibacter_all447_genomes_v01.tsv"
REP_TABLE = "Methanobrevibacter_ANI99_AF50_146_representatives_v01.tsv"
ALL_SET = "Methanobrevibacter_all447"
REP_SET = "Methanobrevibacter_ANI99_reps146"

PUBLIC_COLUMNS = [
    "analysis_id",
    "genome_id",
    "data_source",
    "source_group",
    "cluster_id",
    "final_representative_analysis_id",
    "checkm2_completeness",
    "checkm2_contamination",
    "checkm2_quality_tier",
    "assembly_total_bp",
    "assembly_contigs",
    "assembly_N50_bp",
    "assembly_GC_percent",
    "mcr_genome_status",
    "strict_mcrA_copies",
    "strict_McrABG_loci",
    "exact_MCRII_split_loci",
    "MCRI_like_loci",
    "MCRII_architecture_loci",
    "assigned_domain",
    "assigned_phylum",
    "assigned_class",
    "assigned_order",
    "assigned_family",
    "assigned_genus",
    "assigned_species",
    "assigned_classification",
]

DROP_COLUMN_PATTERN = re.compile(
    r"(?:^|_)(?:path|dir|directory|fasta|summary_file)(?:$|_)", re.IGNORECASE
)
ABSOLUTE_PATH_PATTERN = re.compile(
    r"(?:^|[\t\n])/(?:home|Users|public|data|scratch)/"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--build-sequence-archives",
        action="store_true",
        help="Create dereferenced all-447 and representative-146 tar.gz archives.",
    )
    return parser.parse_args()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def digest(path: Path, algorithm: str = "sha256") -> str:
    value = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def sanitize_curated_table(source: Path, destination: Path) -> tuple[int, int]:
    rows = read_tsv(source)
    if not rows:
        raise ValueError(f"Empty curated table: {source}")
    fields = [
        field
        for field in rows[0]
        if not DROP_COLUMN_PATTERN.search(field)
        and field not in {"assigned_gtdb_summary_file", "gtdb_summary_file"}
    ]
    replacements = 0
    cleaned: list[dict[str, object]] = []
    for row in rows:
        current: dict[str, object] = {}
        for field in fields:
            value = row.get(field, "")
            if isinstance(value, str) and value.startswith("/"):
                value = Path(value).name
                replacements += 1
            current[field] = value
        cleaned.append(current)
    write_tsv(destination, cleaned, fields)
    return len(cleaned), replacements


def create_deterministic_archive(source_dir: Path, output: Path) -> None:
    if output.exists() or output.with_suffix("").exists():
        raise FileExistsError(
            f"Refusing to overwrite an existing release archive: {output}"
        )
    tar_path = output.with_suffix("")
    subprocess.run(
        [
            "tar",
            "--sort=name",
            "--mtime=@0",
            "--owner=0",
            "--group=0",
            "--numeric-owner",
            "--dereference",
            "-cf",
            str(tar_path),
            "-C",
            str(source_dir.parent),
            source_dir.name,
        ],
        check=True,
    )
    subprocess.run(["gzip", "-n", "-9", str(tar_path)], check=True)
    if not output.is_file():
        raise RuntimeError(f"Archive was not produced: {output}")


def main() -> None:
    args = parse_args()
    root = args.project_root.resolve()
    target = args.output_dir.resolve()
    curated = root / "09_target_genus/01_curated_tables"
    genome_sets = root / "09_target_genus/02_genome_sets"
    all_dir = genome_sets / ALL_SET
    rep_dir = genome_sets / REP_SET

    all_rows = read_tsv(curated / ALL_TABLE)
    rep_rows = read_tsv(curated / REP_TABLE)
    if len(all_rows) != 447:
        raise ValueError(f"Expected 447 target genomes; observed {len(all_rows)}")
    if len(rep_rows) != 146:
        raise ValueError(f"Expected 146 representatives; observed {len(rep_rows)}")

    all_by_id = {row["analysis_id"]: row for row in all_rows}
    rep_ids = {row["final_representative_analysis_id"] for row in rep_rows}
    if len(all_by_id) != 447 or len(rep_ids) != 146:
        raise ValueError("Genome or representative identifiers are not unique")
    if not rep_ids.issubset(all_by_id):
        missing = sorted(rep_ids - set(all_by_id))
        raise ValueError(f"Representatives absent from all-447 cohort: {missing}")

    metadata_dir = target / "metadata"
    archive_dir = target / "archives_REVIEW_RIGHTS_BEFORE_PUBLICATION"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    archive_dir.mkdir(parents=True, exist_ok=True)

    public_rows: list[dict[str, object]] = []
    sequence_manifest: list[dict[str, object]] = []
    missing_files: list[str] = []
    broken_links: list[str] = []
    for analysis_id in sorted(all_by_id):
        source = all_dir / f"{analysis_id}.fna"
        if not source.exists():
            missing_files.append(analysis_id)
            continue
        if source.is_symlink() and not source.resolve().is_file():
            broken_links.append(analysis_id)
            continue
        sequence_sha256 = digest(source)
        row = all_by_id[analysis_id]
        output_row = {field: row.get(field, "") for field in PUBLIC_COLUMNS}
        output_row.update(
            {
                "is_ANI99_AF50_representative": analysis_id in rep_ids,
                "archive_member_all447": f"{ALL_SET}/{analysis_id}.fna",
                "archive_member_representatives146": (
                    f"{REP_SET}/{analysis_id}.fna" if analysis_id in rep_ids else ""
                ),
                "sequence_sha256": sequence_sha256,
            }
        )
        public_rows.append(output_row)
        sequence_manifest.append(
            {
                "analysis_id": analysis_id,
                "bytes": source.stat().st_size,
                "sha256": sequence_sha256,
                "is_ANI99_AF50_representative": analysis_id in rep_ids,
            }
        )

    if missing_files or broken_links or len(public_rows) != 447:
        raise RuntimeError(
            json.dumps(
                {"missing_files": missing_files, "broken_links": broken_links},
                indent=2,
            )
        )

    public_fields = PUBLIC_COLUMNS + [
        "is_ANI99_AF50_representative",
        "archive_member_all447",
        "archive_member_representatives146",
        "sequence_sha256",
    ]
    write_tsv(
        metadata_dir / "Methanobrevibacter_genome_metadata_all447_v01.tsv",
        public_rows,
        public_fields,
    )
    write_tsv(
        metadata_dir / "Methanobrevibacter_genome_SHA256_all447_v01.tsv",
        sequence_manifest,
        ["analysis_id", "bytes", "sha256", "is_ANI99_AF50_representative"],
    )

    sanitized_audit: list[dict[str, object]] = []
    sanitized_dir = metadata_dir / "curated_tables_sanitized"
    for source in sorted(curated.glob("*.tsv")):
        rows_written, replacements = sanitize_curated_table(
            source, sanitized_dir / source.name
        )
        sanitized_audit.append(
            {
                "table": source.name,
                "rows": rows_written,
                "absolute_values_replaced_by_basename": replacements,
            }
        )
    write_tsv(
        metadata_dir / "curated_table_sanitization_audit_v01.tsv",
        sanitized_audit,
        ["table", "rows", "absolute_values_replaced_by_basename"],
    )

    archives: list[Path] = []
    if args.build_sequence_archives:
        all_archive = archive_dir / f"{ALL_SET}_v01.tar.gz"
        rep_archive = archive_dir / f"{REP_SET}_v01.tar.gz"
        create_deterministic_archive(all_dir, all_archive)
        create_deterministic_archive(rep_dir, rep_archive)
        archives.extend([all_archive, rep_archive])

    path_scan_hits: list[str] = []
    for table in metadata_dir.rglob("*.tsv"):
        if ABSOLUTE_PATH_PATTERN.search(table.read_text(encoding="utf-8")):
            path_scan_hits.append(str(table.relative_to(target)))
    if path_scan_hits:
        raise RuntimeError(f"Absolute paths remain in release tables: {path_scan_hits}")

    audit = {
        "schema_version": "figshare-genome-release-audit-v01",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "decision": "PASS",
        "all_genomes": len(public_rows),
        "ani99_af50_representatives": len(rep_ids),
        "missing_genomes": 0,
        "broken_symlinks": 0,
        "absolute_path_hits_in_public_tables": 0,
        "sequence_archives_built": args.build_sequence_archives,
        "archive_files": [str(path.relative_to(target)) for path in archives],
        "rights_boundary": (
            "Sequence archives are technical candidates only until every source "
            "resource has passed redistribution and attribution review."
        ),
    }
    (target / "RELEASE_AUDIT_v01.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )

    artifact_rows: list[dict[str, object]] = []
    for path in sorted(
        p for p in target.rglob("*") if p.is_file() and p.name != "MANIFEST_v01.tsv"
    ):
        artifact_rows.append(
            {
                "artifact": str(path.relative_to(target)),
                "bytes": path.stat().st_size,
                "sha256": digest(path),
                "md5": digest(path, "md5"),
            }
        )
    write_tsv(
        target / "MANIFEST_v01.tsv",
        artifact_rows,
        ["artifact", "bytes", "sha256", "md5"],
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
