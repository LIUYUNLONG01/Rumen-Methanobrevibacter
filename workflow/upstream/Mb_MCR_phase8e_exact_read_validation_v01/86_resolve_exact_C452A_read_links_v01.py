#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import pandas as pd


ACCESSION_PATTERNS = {
    "run": re.compile(r"\b(?:ERR|SRR|DRR|CRR)\d+\b"),
    "experiment": re.compile(r"\b(?:ERX|SRX|DRX|CRX)\d+\b"),
    "study": re.compile(r"\b(?:ERP|SRP|DRP|CRP)\d+\b"),
    "project": re.compile(r"\bPRJ(?:EB|NA|DB|CA)\d+\b"),
    "sample": re.compile(
        r"\b(?:(?:ERS|SRS|DRS|CRS)\d+|"
        r"SAM(?:EA|N|D)\d+)\b"
    ),
    "assembly": re.compile(r"\bGC[AF]_\d+\.\d+\b"),
}

TEXT_SUFFIXES = {
    ".tsv",
    ".csv",
    ".txt",
    ".tab",
    ".map",
    ".manifest",
}

ENA_XML_URL = (
    "https://www.ebi.ac.uk/ena/browser/api/xml/{accession}"
)
ENA_FILEREPORT_URL = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport"
)

READ_RUN_FIELDS = [
    "run_accession",
    "study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "experiment_accession",
    "library_name",
    "library_layout",
    "library_strategy",
    "library_source",
    "instrument_platform",
    "instrument_model",
    "fastq_ftp",
    "fastq_md5",
    "fastq_bytes",
    "submitted_ftp",
    "submitted_md5",
    "submitted_bytes",
]


def accessions_from_text(text: str) -> dict[str, list[str]]:
    return {
        category: sorted(set(pattern.findall(text)))
        for category, pattern in ACCESSION_PATTERNS.items()
    }


def exact_candidate_assemblies(
    analysis: Path,
    candidates: pd.DataFrame,
) -> pd.DataFrame:
    mapping_path = (
        analysis
        / "08_quality_taxonomy"
        / "05_gtdb_integration_v03_authoritative"
        / "all1119_authoritative_GTDB_mapping_diagnostics_v03.tsv"
    )
    crosswalk_path = (
        analysis
        / "08_quality_taxonomy"
        / "05_gtdb_integration_v03_authoritative"
        / "authoritative_global_v13_batchfile_crosswalk_v03.tsv"
    )

    for path in (mapping_path, crosswalk_path):
        if not path.is_file():
            raise SystemExit(f"Required Phase 6B input missing: {path}")

    mapping = pd.read_csv(
        mapping_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    crosswalk = pd.read_csv(
        crosswalk_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    candidate_map = candidates[
        [
            "evidence_level",
            "haplotype_id",
            "analysis_id",
            "cluster_id",
            "GTDB_species",
            "data_source",
            "source_group",
            "contig_id",
            "contig_length_bp",
            "gene_start",
            "gene_end",
            "gene_strand_numeric",
            "focal_genomic_codon_start",
            "focal_genomic_codon_end",
            "genomic_codon_reference_orientation",
            "coding_codon_McrA_orientation",
            "minimum_distance_to_contig_edge_bp",
            "contig_edge_warning_lt500bp",
        ]
    ].merge(
        mapping[
            [
                "analysis_id",
                "selected_authoritative_user_genome",
                "mapping_status",
            ]
        ],
        on="analysis_id",
        how="left",
        validate="one_to_one",
    ).merge(
        crosswalk[
            [
                "user_genome",
                "resolved_input_fasta",
                "batchfile",
                "authoritative_chunk_id",
            ]
        ],
        left_on="selected_authoritative_user_genome",
        right_on="user_genome",
        how="left",
        validate="one_to_one",
    )

    assembly_rows = []

    for _, row in candidate_map.iterrows():
        text = " ".join(
            [
                row["analysis_id"],
                row["resolved_input_fasta"],
            ]
        )
        assemblies = ACCESSION_PATTERNS["assembly"].findall(text)

        if len(set(assemblies)) != 1:
            raise SystemExit(
                "Could not resolve exactly one authoritative assembly "
                f"for {row['analysis_id']}: {sorted(set(assemblies))}"
            )

        assembly_rows.append(
            {
                **row.to_dict(),
                "assembly_accession": assemblies[0],
            }
        )

    result = pd.DataFrame(assembly_rows)

    if result["assembly_accession"].duplicated().any():
        raise SystemExit(
            "Two C452A candidates unexpectedly resolve to the same "
            "authoritative assembly accession"
        )

    return result


def scan_local_exact_metadata(
    pangenome_root: Path,
    candidates: pd.DataFrame,
) -> pd.DataFrame:
    tokens_by_analysis: dict[str, set[str]] = {}

    for _, row in candidates.iterrows():
        tokens_by_analysis[row["analysis_id"]] = {
            row["analysis_id"],
            row["assembly_accession"],
        }

    files = []

    metadata_root = pangenome_root / "01_metadata"

    if metadata_root.is_dir():
        for path in metadata_root.rglob("*"):
            if not path.is_file():
                continue

            if (
                path.suffix.lower() in TEXT_SUFFIXES
                or any(
                    keyword in path.name.lower()
                    for keyword in (
                        "metadata",
                        "manifest",
                        "map",
                        "summary",
                        "candidate",
                        "master",
                    )
                )
            ):
                try:
                    if path.stat().st_size <= 100_000_000:
                        files.append(path)
                except OSError:
                    pass

    rows = []

    for ordinal, path in enumerate(sorted(set(files)), start=1):
        try:
            with path.open(
                "r",
                encoding="utf-8",
                errors="replace",
            ) as handle:
                for line_number, line in enumerate(handle, start=1):
                    for analysis_id, tokens in tokens_by_analysis.items():
                        matched = sorted(
                            token for token in tokens if token in line
                        )

                        if not matched:
                            continue

                        accessions = accessions_from_text(line)

                        rows.append(
                            {
                                "analysis_id": analysis_id,
                                "metadata_file": str(path),
                                "line_number": line_number,
                                "matched_exact_tokens": ";".join(matched),
                                "run_accessions": ";".join(
                                    accessions["run"]
                                ),
                                "study_accessions": ";".join(
                                    accessions["study"]
                                ),
                                "project_accessions": ";".join(
                                    accessions["project"]
                                ),
                                "sample_accessions": ";".join(
                                    accessions["sample"]
                                ),
                                "assembly_accessions": ";".join(
                                    accessions["assembly"]
                                ),
                                "raw_line": line.rstrip("\n\r")[:20000],
                            }
                        )

        except Exception:
            continue

        if ordinal % 250 == 0 or ordinal == len(files):
            print(
                f"[INFO] Exact local metadata scan: "
                f"{ordinal}/{len(files)} files"
            )

    return pd.DataFrame(
        rows,
        columns=[
            "analysis_id",
            "metadata_file",
            "line_number",
            "matched_exact_tokens",
            "run_accessions",
            "study_accessions",
            "project_accessions",
            "sample_accessions",
            "assembly_accessions",
            "raw_line",
        ],
    )


def fetch_url(
    url: str,
    destination: Path,
    timeout: int,
    retries: int = 4,
) -> bytes:
    destination.parent.mkdir(parents=True, exist_ok=True)

    if destination.is_file() and destination.stat().st_size > 0:
        return destination.read_bytes()

    last_error: Exception | None = None

    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "Mb-MCR-smallpaper/Phase8E",
            "Accept": "*/*",
        },
    )

    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(
                request,
                timeout=timeout,
            ) as response:
                content = response.read()

            destination.write_bytes(content)
            return content

        except Exception as exc:
            last_error = exc

            if attempt < retries:
                time.sleep(2 ** attempt)

    raise RuntimeError(
        f"Failed to retrieve URL after {retries} attempts: "
        f"{url}; error={last_error}"
    )


def parse_assembly_xml(content: bytes) -> dict[str, list[str]]:
    text = content.decode("utf-8", errors="replace")
    accessions = accessions_from_text(text)

    try:
        root = ET.fromstring(content)

        for element in root.iter():
            for value in element.attrib.values():
                nested = accessions_from_text(value)

                for category, items in nested.items():
                    accessions[category] = sorted(
                        set(accessions[category]) | set(items)
                    )

            if element.text:
                nested = accessions_from_text(element.text)

                for category, items in nested.items():
                    accessions[category] = sorted(
                        set(accessions[category]) | set(items)
                    )

    except ET.ParseError:
        pass

    return accessions


def fetch_filereport(
    accession: str,
    cache_path: Path,
    timeout: int,
) -> pd.DataFrame:
    query = urllib.parse.urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ",".join(READ_RUN_FIELDS),
            "format": "tsv",
            "download": "false",
        }
    )
    url = f"{ENA_FILEREPORT_URL}?{query}"

    try:
        content = fetch_url(
            url=url,
            destination=cache_path,
            timeout=timeout,
        )
    except Exception as exc:
        cache_path.with_suffix(
            cache_path.suffix + ".error.txt"
        ).write_text(str(exc), encoding="utf-8")
        return pd.DataFrame(columns=READ_RUN_FIELDS)

    text = content.decode("utf-8", errors="replace").strip()

    if not text:
        return pd.DataFrame(columns=READ_RUN_FIELDS)

    try:
        dataframe = pd.read_csv(
            cache_path,
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
    except Exception:
        return pd.DataFrame(columns=READ_RUN_FIELDS)

    if "run_accession" not in dataframe.columns:
        return pd.DataFrame(columns=READ_RUN_FIELDS)

    return dataframe


def semicolon_values(series: pd.Series) -> set[str]:
    result = set()

    for value in series:
        result.update(
            token
            for token in str(value).split(";")
            if token
        )

    return result


def main() -> int:
    parser = argparse.ArgumentParser()

    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--pangenome-root", required=True)
    parser.add_argument("--timeout-seconds", type=int, default=45)
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use only cached ENA responses and local exact metadata.",
    )

    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    pangenome_root = Path(
        args.pangenome_root
    ).expanduser().resolve()

    phase8d_path = (
        analysis
        / "14_C452A_candidate_locus_validation"
        / "01_tables"
        / "C452A_candidate_contig_boundary_corrected_v01.tsv"
    )

    if not phase8d_path.is_file():
        raise SystemExit(f"Phase 8D candidate table missing: {phase8d_path}")

    candidates = pd.read_csv(
        phase8d_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if len(candidates) != 3:
        raise SystemExit(
            f"Expected 3 C452A candidates; observed {len(candidates)}"
        )

    out = analysis / "15_C452A_raw_read_validation"
    manifest_dir = out / "01_manifest"
    cache_dir = out / "00_ena_cache"

    manifest_dir.mkdir(parents=True, exist_ok=True)
    cache_dir.mkdir(parents=True, exist_ok=True)

    exact = exact_candidate_assemblies(
        analysis=analysis,
        candidates=candidates,
    )

    exact.to_csv(
        manifest_dir
        / "C452A_authoritative_assembly_crosswalk_v01.tsv",
        sep="\t",
        index=False,
    )

    local_hits = scan_local_exact_metadata(
        pangenome_root=pangenome_root,
        candidates=exact,
    )

    local_hits.to_csv(
        manifest_dir
        / "C452A_exact_local_metadata_hits_v01.tsv",
        sep="\t",
        index=False,
    )

    resolution_rows = []
    run_rows = []

    for _, candidate in exact.iterrows():
        analysis_id = candidate["analysis_id"]
        assembly = candidate["assembly_accession"]

        local = local_hits[
            local_hits["analysis_id"].eq(analysis_id)
        ]

        local_runs = sorted(semicolon_values(local["run_accessions"]))
        local_samples = sorted(
            semicolon_values(local["sample_accessions"])
        )
        local_projects = sorted(
            semicolon_values(local["project_accessions"])
        )
        local_studies = sorted(
            semicolon_values(local["study_accessions"])
        )

        xml_path = cache_dir / f"{assembly}.xml"
        xml_accessions = {
            category: []
            for category in ACCESSION_PATTERNS
        }
        xml_status = ""

        if args.offline and not xml_path.is_file():
            xml_status = "OFFLINE_NO_CACHE"
        else:
            try:
                content = fetch_url(
                    url=ENA_XML_URL.format(accession=assembly),
                    destination=xml_path,
                    timeout=args.timeout_seconds,
                )
                xml_accessions = parse_assembly_xml(content)
                xml_status = "XML_RETRIEVED"
            except Exception as exc:
                xml_status = f"XML_ERROR:{exc}"

        exact_report = fetch_filereport(
            accession=assembly,
            cache_path=cache_dir
            / f"{assembly}.read_run.tsv",
            timeout=args.timeout_seconds,
        )

        exact_run_frames = []

        if not exact_report.empty:
            exact_report = exact_report.copy()
            exact_report["link_basis"] = "ASSEMBLY_ACCESSION"
            exact_report["link_accession"] = assembly
            exact_run_frames.append(exact_report)

        sample_accessions = sorted(
            set(local_samples)
            | set(xml_accessions["sample"])
        )
        project_accessions = sorted(
            set(local_projects)
            | set(xml_accessions["project"])
        )
        study_accessions = sorted(
            set(local_studies)
            | set(xml_accessions["study"])
        )

        for sample in sample_accessions:
            report = fetch_filereport(
                accession=sample,
                cache_path=cache_dir
                / f"{sample}.read_run.tsv",
                timeout=args.timeout_seconds,
            )

            if not report.empty:
                report = report.copy()
                report["link_basis"] = "EXACT_SAMPLE_ACCESSION"
                report["link_accession"] = sample
                exact_run_frames.append(report)

        exact_runs = (
            pd.concat(
                exact_run_frames,
                ignore_index=True,
                sort=False,
            )
            if exact_run_frames
            else pd.DataFrame(
                columns=READ_RUN_FIELDS
                + ["link_basis", "link_accession"]
            )
        )

        exact_runs = exact_runs.drop_duplicates(
            subset=["run_accession"],
            keep="first",
        )

        local_exact_runs = set(local_runs)
        ena_exact_runs = set(
            exact_runs["run_accession"]
        ) if not exact_runs.empty else set()

        combined_exact_runs = sorted(
            local_exact_runs | ena_exact_runs
        )

        project_reports = []

        if not combined_exact_runs:
            for accession in sorted(
                set(project_accessions) | set(study_accessions)
            ):
                report = fetch_filereport(
                    accession=accession,
                    cache_path=cache_dir
                    / f"{accession}.read_run.tsv",
                    timeout=args.timeout_seconds,
                )

                if not report.empty:
                    report = report.copy()
                    report["link_basis"] = "PROJECT_OR_STUDY_ONLY"
                    report["link_accession"] = accession
                    project_reports.append(report)

        project_run_count = (
            pd.concat(
                project_reports,
                ignore_index=True,
                sort=False,
            )["run_accession"].nunique()
            if project_reports
            else 0
        )

        if len(combined_exact_runs) == 1:
            status = "READY_EXACT_SINGLE_RUN"
        elif len(combined_exact_runs) > 1:
            status = "AMBIGUOUS_MULTIPLE_EXACT_RUNS"
        elif project_run_count > 0:
            status = "PROJECT_LEVEL_ONLY_NOT_SELECTABLE"
        elif xml_status.startswith("XML_ERROR") or (
            xml_status == "OFFLINE_NO_CACHE"
        ):
            status = "NETWORK_OR_CACHE_INCOMPLETE"
        else:
            status = "NO_EXACT_RAW_READ_LINK"

        resolution_rows.append(
            {
                **candidate.to_dict(),
                "local_exact_run_accessions": ";".join(local_runs),
                "local_exact_sample_accessions": ";".join(local_samples),
                "local_exact_project_accessions": ";".join(local_projects),
                "assembly_xml_status": xml_status,
                "xml_run_accessions": ";".join(
                    xml_accessions["run"]
                ),
                "xml_sample_accessions": ";".join(
                    xml_accessions["sample"]
                ),
                "xml_project_accessions": ";".join(
                    xml_accessions["project"]
                ),
                "xml_study_accessions": ";".join(
                    xml_accessions["study"]
                ),
                "exact_linked_run_accessions": ";".join(
                    combined_exact_runs
                ),
                "exact_linked_run_count": len(combined_exact_runs),
                "project_or_study_run_count": project_run_count,
                "read_link_resolution_status": status,
                "selection_guardrail": (
                    "Project-level run lists are never auto-selected"
                ),
            }
        )

        for run_accession in combined_exact_runs:
            metadata = exact_runs[
                exact_runs["run_accession"].eq(run_accession)
            ]

            if not metadata.empty:
                metadata_row = metadata.iloc[0].to_dict()
            else:
                run_report = fetch_filereport(
                    accession=run_accession,
                    cache_path=cache_dir
                    / f"{run_accession}.read_run.tsv",
                    timeout=args.timeout_seconds,
                )
                metadata_row = (
                    run_report.iloc[0].to_dict()
                    if not run_report.empty
                    else {}
                )

            run_rows.append(
                {
                    "evidence_level": candidate["evidence_level"],
                    "haplotype_id": candidate["haplotype_id"],
                    "analysis_id": analysis_id,
                    "cluster_id": candidate["cluster_id"],
                    "assembly_accession": assembly,
                    "run_accession": run_accession,
                    "read_link_resolution_status": status,
                    **{
                        field: metadata_row.get(field, "")
                        for field in READ_RUN_FIELDS
                    },
                }
            )

    resolution = pd.DataFrame(resolution_rows).sort_values(
        ["evidence_level", "haplotype_id"]
    )
    runs = pd.DataFrame(
        run_rows,
        columns=[
            "evidence_level",
            "haplotype_id",
            "analysis_id",
            "cluster_id",
            "assembly_accession",
            "run_accession",
            "read_link_resolution_status",
            *READ_RUN_FIELDS,
        ],
    )

    resolution.to_csv(
        manifest_dir
        / "C452A_exact_read_link_resolution_v01.tsv",
        sep="\t",
        index=False,
    )
    runs.to_csv(
        manifest_dir
        / "C452A_exact_run_file_manifest_v01.tsv",
        sep="\t",
        index=False,
    )

    qa = [
        ("candidate_assemblies", len(resolution)),
        (
            "ready_exact_single_run_candidates",
            int(
                resolution["read_link_resolution_status"]
                .eq("READY_EXACT_SINGLE_RUN")
                .sum()
            ),
        ),
        (
            "ambiguous_exact_run_candidates",
            int(
                resolution["read_link_resolution_status"]
                .eq("AMBIGUOUS_MULTIPLE_EXACT_RUNS")
                .sum()
            ),
        ),
        (
            "project_level_only_candidates",
            int(
                resolution["read_link_resolution_status"]
                .eq("PROJECT_LEVEL_ONLY_NOT_SELECTABLE")
                .sum()
            ),
        ),
        (
            "no_exact_link_candidates",
            int(
                resolution["read_link_resolution_status"]
                .eq("NO_EXACT_RAW_READ_LINK")
                .sum()
            ),
        ),
        (
            "network_or_cache_incomplete_candidates",
            int(
                resolution["read_link_resolution_status"]
                .eq("NETWORK_OR_CACHE_INCOMPLETE")
                .sum()
            ),
        ),
        ("exact_run_manifest_rows", len(runs)),
    ]

    with (
        manifest_dir
        / "phase8e_read_link_resolution_QA_v01.tsv"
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
        writer.writerow(["metric", "value"])
        writer.writerows(qa)

    for key, value in qa:
        print(f"{key}: {value}")

    print("\nExact read-link resolution:")
    print(
        resolution[
            [
                "evidence_level",
                "haplotype_id",
                "analysis_id",
                "assembly_accession",
                "exact_linked_run_accessions",
                "project_or_study_run_count",
                "read_link_resolution_status",
            ]
        ].to_string(index=False)
    )

    print(
        "\n[DONE] Exact assembly-to-read resolution completed."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
