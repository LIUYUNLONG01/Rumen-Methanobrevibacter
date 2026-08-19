#!/usr/bin/env python3
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

KO_TO_GENE = {
    "K00399": "mcrA",
    "K00401": "mcrB",
    "K00402": "mcrG",
    "K03421": "mcrC",
    "K03422": "mcrD",
}


def parse_tblout(path: Path) -> dict[str, dict]:
    result = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(maxsplit=18)
            result[fields[0]] = {
                "full_evalue": float(fields[4]),
                "full_score": float(fields[5]),
                "full_bias": float(fields[6]),
            }
    return result


def parse_domtblout(path: Path) -> dict[str, dict]:
    result = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(maxsplit=22)
            protein_id = fields[0]
            row = {
                "target_length_aa": int(fields[2]),
                "hmm_length": int(fields[5]),
                "domain_c_evalue": float(fields[11]),
                "domain_i_evalue": float(fields[12]),
                "domain_score": float(fields[13]),
                "domain_bias": float(fields[14]),
                "hmm_from": int(fields[15]),
                "hmm_to": int(fields[16]),
                "ali_from": int(fields[17]),
                "ali_to": int(fields[18]),
                "env_from": int(fields[19]),
                "env_to": int(fields[20]),
                "domain_accuracy": float(fields[21]),
            }
            if (
                protein_id not in result
                or row["domain_score"] > result[protein_id]["domain_score"]
            ):
                result[protein_id] = row
    return result


def parse_prodigal(description: str) -> dict:
    result = {
        "gene_start": None,
        "gene_end": None,
        "gene_strand_numeric": None,
        "partial_code": "",
    }
    chunks = description.split(" # ")
    if len(chunks) >= 5:
        result["gene_start"] = int(chunks[1])
        result["gene_end"] = int(chunks[2])
        result["gene_strand_numeric"] = int(chunks[3])
        for item in chunks[4].split(";"):
            if "=" in item:
                key, value = item.strip().split("=", 1)
                if key == "partial":
                    result["partial_code"] = value
    return result


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--db-tag", default="kofam_download_20260715")
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "05_mcr_extraction_v2_unique_ids"
    thresholds = pd.read_csv(
        analysis / "00_db" / args.db_tag / "mcr_target_profiles"
        / "mcr_target_thresholds.tsv",
        sep="\t", dtype=str, keep_default_na=False,
    ).set_index("knum")
    search = root / "03_kofam_search"
    faa = root / "02_combined_proteins" / "all_snapshot_v10_unique_proteins.faa"
    out = root / "04_mcr_hits"
    out.mkdir(parents=True, exist_ok=True)

    model_hits = {}
    candidate_ids = set()
    for ko in KO_TO_GENE:
        full = parse_tblout(search / f"{ko}.tblout")
        domain = parse_domtblout(search / f"{ko}.domtblout")
        model_hits[ko] = (full, domain)
        candidate_ids.update(full)
        candidate_ids.update(domain)

    sequences = {}
    duplicate_candidate_ids = set()
    for record in SeqIO.parse(str(faa), "fasta"):
        if record.id not in candidate_ids:
            continue
        if record.id in sequences:
            duplicate_candidate_ids.add(record.id)
        sequences[record.id] = record

    if duplicate_candidate_ids:
        raise SystemExit(
            f"Duplicate candidate protein IDs: {len(duplicate_candidate_ids)}"
        )
    missing = candidate_ids - set(sequences)
    if missing:
        raise SystemExit(f"Missing candidate sequences: {len(missing)}")

    rows = []
    length_mismatches = []

    for ko, gene in KO_TO_GENE.items():
        full_hits, domain_hits = model_hits[ko]
        threshold = float(thresholds.loc[ko, "threshold"])
        score_type = thresholds.loc[ko, "score_type"].strip().lower()

        for protein_id in sorted(set(full_hits) | set(domain_hits)):
            full = full_hits.get(protein_id, {})
            domain = domain_hits.get(protein_id, {})
            score = (
                full.get("full_score")
                if score_type == "full"
                else domain.get("domain_score")
            )
            if score is None:
                continue

            record = sequences[protein_id]
            sequence_length = len(record.seq)
            target_length = domain.get("target_length_aa")
            length_match = (
                target_length is None or sequence_length == target_length
            )
            if not length_match:
                length_mismatches.append(
                    (protein_id, ko, sequence_length, target_length)
                )

            hmm_cov = None
            protein_cov = None
            if domain:
                hmm_cov = (
                    domain["hmm_to"] - domain["hmm_from"] + 1
                ) / domain["hmm_length"]
                protein_cov = (
                    domain["ali_to"] - domain["ali_from"] + 1
                ) / sequence_length

            rows.append({
                "analysis_id": protein_id.split("|", 1)[0],
                "contig_id": protein_id.rsplit("_", 1)[0],
                "protein_id": protein_id,
                "ko": ko,
                "gene": gene,
                "threshold": threshold,
                "score_type": score_type,
                "selected_score": score,
                "score_over_threshold": score / threshold,
                "passes_kofam_threshold": score >= threshold,
                "protein_length_aa": sequence_length,
                "target_length_aa_hmmer": target_length,
                "length_matches_hmmer": length_match,
                "hmm_coverage": hmm_cov,
                "protein_alignment_coverage": protein_cov,
                **full,
                **domain,
                **parse_prodigal(record.description),
            })

    if length_mismatches:
        pd.DataFrame(
            length_mismatches,
            columns=[
                "protein_id", "ko", "sequence_length",
                "hmmer_target_length",
            ],
        ).to_csv(
            out / "FATAL_length_mismatches_v03.tsv",
            sep="\t", index=False,
        )
        raise SystemExit(
            f"Sequence/HMMER length mismatches: {len(length_mismatches)}"
        )

    all_df = pd.DataFrame(rows)
    all_df.to_csv(
        out / "all_target_kofam_candidates_v03.tsv",
        sep="\t", index=False,
    )

    passing = all_df[all_df["passes_kofam_threshold"]].copy()
    passing["n_passing_kos_for_protein"] = (
        passing.groupby("protein_id")["ko"].transform("nunique")
    )
    passing.to_csv(
        out / "passing_mcr_hits_raw_v03.tsv",
        sep="\t", index=False,
    )

    assigned = (
        passing.sort_values(
            ["protein_id", "score_over_threshold", "selected_score"],
            ascending=[True, False, False],
        )
        .drop_duplicates("protein_id", keep="first")
        .sort_values(["analysis_id", "gene", "protein_id"])
        .reset_index(drop=True)
    )
    assigned.to_csv(
        out / "assigned_mcr_hits_v03.tsv",
        sep="\t", index=False,
    )

    records_by_gene = defaultdict(list)
    for _, row in assigned.iterrows():
        records_by_gene[row["gene"]].append(sequences[row["protein_id"]])

    for gene in ("mcrA", "mcrB", "mcrG", "mcrC", "mcrD"):
        SeqIO.write(
            records_by_gene.get(gene, []),
            out / f"{gene}_assigned_v03.faa",
            "fasta",
        )

    summary = (
        assigned.groupby("gene")
        .agg(
            assigned_hits=("protein_id", "size"),
            genomes_with_hit=("analysis_id", "nunique"),
            partial_hits=(
                "partial_code",
                lambda values: sum(str(value) != "00" for value in values),
            ),
            median_length_aa=("protein_length_aa", "median"),
            median_score_ratio=("score_over_threshold", "median"),
        )
        .reset_index()
    )
    summary.to_csv(
        out / "mcr_hit_summary_by_gene_v03.tsv",
        sep="\t", index=False,
    )

    print(summary.to_string(index=False))
    print(f"candidate_proteins={len(candidate_ids)}")
    print(f"assigned_passing_proteins={len(assigned)}")
    print("length_mismatches=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
