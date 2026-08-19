#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

GENE_ORDER = {
    "mcrB": 0,
    "mcrD": 1,
    "mcrDG_fusion": 2,
    "mcrC": 3,
    "mcrG": 4,
    "mcrA": 5,
}


def normalize_partial(value: object) -> str:
    text = str(value).strip()
    if text in {"", "nan", "None"}:
        return ""
    try:
        return f"{int(float(text)):02d}"
    except ValueError:
        return text.zfill(2)


def to_bool(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def split_clusters(group: pd.DataFrame, max_span: int) -> list[pd.DataFrame]:
    group = group.sort_values(["gene_start", "gene_end", "protein_id"])
    clusters: list[pd.DataFrame] = []
    current: list[int] = []
    start: int | None = None
    end: int | None = None

    for index, row in group.iterrows():
        row_start = int(row["gene_start"])
        row_end = int(row["gene_end"])

        if start is None:
            current = [index]
            start = row_start
            end = row_end
            continue

        proposed_end = max(int(end), row_end)
        if proposed_end - int(start) <= max_span:
            current.append(index)
            end = proposed_end
        else:
            clusters.append(group.loc[current].copy())
            current = [index]
            start = row_start
            end = row_end

    if current:
        clusters.append(group.loc[current].copy())

    return clusters


def intervals_overlap(a1: int, a2: int, b1: int, b2: int) -> int:
    return max(0, min(a2, b2) - max(a1, b1) + 1)


def intervals_gap(a1: int, a2: int, b1: int, b2: int) -> int:
    if intervals_overlap(a1, a2, b1, b2) > 0:
        return 0
    return max(a1, b1) - min(a2, b2) - 1


def representative_rank(row: pd.Series) -> tuple:
    analysis_id = row["analysis_id"]
    source_group = row.get("source_group", "")
    data_source = row.get("data_source", "")

    cultured = (
        source_group == "cultured_isolate_reference"
        or "Hungate1000" in analysis_id
    )
    gca = "GCA_" in analysis_id

    return (
        0 if cultured else 1,
        0 if gca else 1,
        data_source,
        source_group,
        analysis_id,
        row["protein_id"],
    )


def write_metric_table(path: Path, rows: list[tuple[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writerow(["metric", "value"])
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--max-locus-span-bp", type=int, default=25000)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "05_mcr_extraction_v2_unique_ids"
    hit_dir = root / "04_mcr_hits"
    out = analysis / "06_mcra_phylogeny" / "01_curated_inputs"
    out.mkdir(parents=True, exist_ok=True)

    passing = pd.read_csv(
        hit_dir / "passing_mcr_hits_raw_v03.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    assigned = pd.read_csv(
        hit_dir / "assigned_mcr_hits_v03.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    manifest = pd.read_csv(
        analysis
        / "01_manifest"
        / "MCR_input_manifest_snapshot_v10_v01.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    numeric_columns = [
        "selected_score",
        "score_over_threshold",
        "protein_length_aa",
        "hmm_coverage",
        "protein_alignment_coverage",
        "ali_from",
        "ali_to",
        "gene_start",
        "gene_end",
    ]
    for dataframe in (passing, assigned):
        for column in numeric_columns:
            dataframe[column] = pd.to_numeric(
                dataframe[column],
                errors="coerce",
            )
        dataframe["partial_code_normalized"] = (
            dataframe["partial_code"].map(normalize_partial)
        )

    metadata_columns = [
        "analysis_id",
        "data_source",
        "source_group",
        "genome_id",
        "source_snapshot_fasta",
        "fasta_size_bytes",
    ]
    metadata = manifest[metadata_columns].drop_duplicates(
        "analysis_id"
    )

    # Resolve protein-level functional calls and retain true multidomain fusions.
    protein_call_rows: list[dict] = []
    ambiguity_rows: list[dict] = []
    fusion_rows: list[dict] = []

    for protein_id, group in passing.groupby("protein_id"):
        group = group.sort_values(
            ["score_over_threshold", "selected_score"],
            ascending=[False, False],
        )
        genes = set(group["gene"])

        is_dg_fusion = False
        fusion_detail: dict = {}

        if {"mcrD", "mcrG"}.issubset(genes):
            d = group[group["gene"] == "mcrD"].iloc[0]
            g = group[group["gene"] == "mcrG"].iloc[0]

            overlap = intervals_overlap(
                int(d["ali_from"]),
                int(d["ali_to"]),
                int(g["ali_from"]),
                int(g["ali_to"]),
            )
            gap = intervals_gap(
                int(d["ali_from"]),
                int(d["ali_to"]),
                int(g["ali_from"]),
                int(g["ali_to"]),
            )
            union_start = min(
                int(d["ali_from"]),
                int(g["ali_from"]),
            )
            union_end = max(
                int(d["ali_to"]),
                int(g["ali_to"]),
            )
            union_coverage = (
                union_end - union_start + 1
            ) / int(d["protein_length_aa"])

            is_dg_fusion = (
                float(d["hmm_coverage"]) >= 0.85
                and float(g["hmm_coverage"]) >= 0.85
                and overlap <= 10
                and gap <= 20
                and union_coverage >= 0.80
            )

            fusion_detail = {
                "domain_overlap_aa": overlap,
                "domain_gap_aa": gap,
                "domain_union_coverage": union_coverage,
                "mcrD_ali_from": int(d["ali_from"]),
                "mcrD_ali_to": int(d["ali_to"]),
                "mcrG_ali_from": int(g["ali_from"]),
                "mcrG_ali_to": int(g["ali_to"]),
            }

        best = group.iloc[0].to_dict()

        if is_dg_fusion:
            protein_call = "mcrDG_fusion"
            functional_genes = "mcrD,mcrG"
            assignment_method = "nonoverlapping_dual_HMM_domains"
            fusion_rows.append(
                {
                    **best,
                    **fusion_detail,
                    "protein_call": protein_call,
                    "functional_genes": functional_genes,
                }
            )
        elif len(genes) == 1:
            protein_call = next(iter(genes))
            functional_genes = protein_call
            assignment_method = "single_passing_KO"
        else:
            protein_call = best["gene"]
            functional_genes = protein_call
            assignment_method = "best_score_ratio_ambiguous"
            for _, row in group.iterrows():
                ambiguity_rows.append(
                    {
                        **row.to_dict(),
                        "selected_protein_call": protein_call,
                    }
                )

        protein_call_rows.append(
            {
                **best,
                "protein_call": protein_call,
                "functional_genes": functional_genes,
                "assignment_method": assignment_method,
                "n_passing_kos_for_protein": len(genes),
            }
        )

    protein_calls = pd.DataFrame(protein_call_rows)
    protein_calls = protein_calls.merge(
        metadata,
        on="analysis_id",
        how="left",
        validate="many_to_one",
    )

    pd.DataFrame(fusion_rows).to_csv(
        out / "mcrDG_fusion_candidates_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(ambiguity_rows).to_csv(
        out / "other_multiKO_ambiguities_v01.tsv",
        sep="\t",
        index=False,
    )
    protein_calls.to_csv(
        out / "curated_mcr_protein_calls_v01.tsv",
        sep="\t",
        index=False,
    )

    # Fusion-aware locus reconstruction.
    locus_rows: list[dict] = []
    member_rows: list[dict] = []
    locus_counter: defaultdict[str, int] = defaultdict(int)

    for (analysis_id, contig_id), group in protein_calls.groupby(
        ["analysis_id", "contig_id"]
    ):
        for cluster in split_clusters(
            group,
            args.max_locus_span_bp,
        ):
            locus_counter[analysis_id] += 1
            locus_id = (
                f"{analysis_id}__MCRLOCUS"
                f"{locus_counter[analysis_id]:04d}"
            )

            functional_genes: set[str] = set()
            for value in cluster["functional_genes"]:
                functional_genes.update(value.split(","))

            has_fusion = (
                cluster["protein_call"]
                .eq("mcrDG_fusion")
                .any()
            )

            if {
                "mcrA",
                "mcrB",
                "mcrC",
                "mcrD",
                "mcrG",
            }.issubset(functional_genes):
                locus_type = "MCRI_LIKE_BDCGA"
            elif {
                "mcrA",
                "mcrB",
                "mcrD",
                "mcrG",
            }.issubset(functional_genes) and "mcrC" not in functional_genes:
                locus_type = (
                    "MCRII_LIKE_BDGA_DG_FUSION"
                    if has_fusion
                    else "MCRII_LIKE_BDGA"
                )
            elif {
                "mcrA",
                "mcrB",
                "mcrG",
            }.issubset(functional_genes):
                locus_type = "CORE_ABG_OTHER"
            elif "mcrA" in functional_genes:
                locus_type = "MCRA_FRAGMENTED_LOCUS"
            else:
                locus_type = "OTHER_MCR_SUBUNITS_ONLY"

            ordered = cluster.sort_values(
                ["gene_start", "gene_end"]
            )

            locus_rows.append(
                {
                    "locus_id": locus_id,
                    "analysis_id": analysis_id,
                    "contig_id": contig_id,
                    "locus_start": int(
                        cluster["gene_start"].min()
                    ),
                    "locus_end": int(
                        cluster["gene_end"].max()
                    ),
                    "locus_span_bp": int(
                        cluster["gene_end"].max()
                        - cluster["gene_start"].min()
                        + 1
                    ),
                    "locus_type": locus_type,
                    "has_mcrDG_fusion": has_fusion,
                    "functional_genes_present": ",".join(
                        sorted(
                            functional_genes,
                            key=lambda gene: GENE_ORDER.get(
                                gene,
                                99,
                            ),
                        )
                    ),
                    "observed_protein_order": ",".join(
                        ordered["protein_call"]
                    ),
                    "partial_protein_count": int(
                        sum(
                            ordered[
                                "partial_code_normalized"
                            ]
                            != "00"
                        )
                    ),
                    "protein_count": len(cluster),
                }
            )

            for _, row in cluster.iterrows():
                member_rows.append(
                    {
                        "locus_id": locus_id,
                        **row.to_dict(),
                    }
                )

    loci = pd.DataFrame(locus_rows)
    locus_members = pd.DataFrame(member_rows)
    loci.to_csv(
        out / "fusion_aware_mcr_loci_v01.tsv",
        sep="\t",
        index=False,
    )
    locus_members.to_csv(
        out / "fusion_aware_mcr_locus_members_v01.tsv",
        sep="\t",
        index=False,
    )

    mcrA_locus = (
        locus_members[
            locus_members["protein_call"] == "mcrA"
        ][
            [
                "protein_id",
                "locus_id",
            ]
        ]
        .merge(
            loci[
                [
                    "locus_id",
                    "locus_type",
                    "has_mcrDG_fusion",
                    "functional_genes_present",
                ]
            ],
            on="locus_id",
            how="left",
            validate="many_to_one",
        )
    )

    # Strict McrA sequence set.
    mcrA = assigned[assigned["gene"] == "mcrA"].copy()
    mcrA = mcrA.merge(
        metadata,
        on="analysis_id",
        how="left",
        validate="many_to_one",
    ).merge(
        mcrA_locus,
        on="protein_id",
        how="left",
        validate="one_to_one",
    )

    mcrA["length_matches_hmmer_bool"] = (
        mcrA["length_matches_hmmer"].map(to_bool)
    )
    mcrA["is_nonpartial"] = (
        mcrA["partial_code_normalized"] == "00"
    )
    mcrA["strict_full_length"] = (
        mcrA["is_nonpartial"]
        & mcrA["protein_length_aa"].between(540, 580)
        & (mcrA["hmm_coverage"] >= 0.95)
        & (mcrA["protein_alignment_coverage"] >= 0.95)
        & mcrA["length_matches_hmmer_bool"]
    )

    reasons = []
    for _, row in mcrA.iterrows():
        current = []
        if not row["is_nonpartial"]:
            current.append("PRODIGAL_PARTIAL")
        if not 540 <= row["protein_length_aa"] <= 580:
            current.append("LENGTH_OUTSIDE_540_580")
        if row["hmm_coverage"] < 0.95:
            current.append("HMM_COVERAGE_LT_0.95")
        if row["protein_alignment_coverage"] < 0.95:
            current.append("PROTEIN_ALIGNMENT_COVERAGE_LT_0.95")
        if not row["length_matches_hmmer_bool"]:
            current.append("HMMER_LENGTH_MISMATCH")
        reasons.append(";".join(current))
    mcrA["strict_exclusion_reason"] = reasons

    mcrA.to_csv(
        out / "mcrA_all_assigned_with_locus_v01.tsv",
        sep="\t",
        index=False,
    )

    strict = mcrA[mcrA["strict_full_length"]].copy()
    excluded = mcrA[~mcrA["strict_full_length"]].copy()
    strict.to_csv(
        out / "mcrA_strict_full_length_v01.tsv",
        sep="\t",
        index=False,
    )
    excluded.to_csv(
        out / "mcrA_excluded_from_phylogeny_v01.tsv",
        sep="\t",
        index=False,
    )

    records = {
        record.id: record
        for record in SeqIO.parse(
            str(hit_dir / "mcrA_assigned_v03.faa"),
            "fasta",
        )
    }
    if len(records) != len(mcrA):
        raise SystemExit(
            f"Expected {len(mcrA)} unique McrA records, "
            f"observed {len(records)}"
        )

    for _, row in mcrA.iterrows():
        record = records.get(row["protein_id"])
        if record is None:
            raise SystemExit(
                f"Missing McrA sequence: {row['protein_id']}"
            )
        if len(record.seq) != int(row["protein_length_aa"]):
            raise SystemExit(
                f"Length mismatch after curation: "
                f"{row['protein_id']}"
            )

    strict_records = [
        records[protein_id]
        for protein_id in strict["protein_id"]
    ]
    SeqIO.write(
        strict_records,
        out / "mcrA_strict_full_length_all_v01.faa",
        "fasta",
    )

    # Exact amino-acid haplotypes.
    hash_groups: defaultdict[str, list[str]] = defaultdict(list)
    for record in strict_records:
        digest = hashlib.sha256(
            str(record.seq).encode()
        ).hexdigest()
        hash_groups[digest].append(record.id)

    hap_rows: list[dict] = []
    hap_summary_rows: list[dict] = []
    hap_records: list[SeqRecord] = []

    strict_index = strict.set_index("protein_id")
    sorted_hashes = sorted(hash_groups)

    for ordinal, digest in enumerate(sorted_hashes, start=1):
        hap_id = f"MCRA_HAP{ordinal:04d}"
        protein_ids = sorted(hash_groups[digest])

        candidate_rows = strict_index.loc[
            protein_ids
        ].reset_index()

        representative_row = min(
            (
                row
                for _, row in candidate_rows.iterrows()
            ),
            key=representative_rank,
        )
        representative_id = representative_row["protein_id"]
        representative_record = records[representative_id]

        hap_records.append(
            SeqRecord(
                representative_record.seq,
                id=hap_id,
                description=(
                    f"representative={representative_id} "
                    f"members={len(protein_ids)} "
                    f"genomes={candidate_rows['analysis_id'].nunique()}"
                ),
            )
        )

        locus_types = Counter(
            candidate_rows["locus_type"].fillna(
                "UNRESOLVED"
            )
        )
        data_sources = Counter(
            candidate_rows["data_source"].fillna(
                "UNRESOLVED"
            )
        )

        hap_summary_rows.append(
            {
                "haplotype_id": hap_id,
                "sha256": digest,
                "sequence_length_aa": len(
                    representative_record.seq
                ),
                "protein_count": len(protein_ids),
                "genome_count": candidate_rows[
                    "analysis_id"
                ].nunique(),
                "representative_protein_id": representative_id,
                "representative_analysis_id": (
                    representative_row["analysis_id"]
                ),
                "representative_data_source": (
                    representative_row["data_source"]
                ),
                "representative_source_group": (
                    representative_row["source_group"]
                ),
                "locus_type_counts": "|".join(
                    f"{key}:{value}"
                    for key, value in sorted(
                        locus_types.items()
                    )
                ),
                "data_source_counts": "|".join(
                    f"{key}:{value}"
                    for key, value in sorted(
                        data_sources.items()
                    )
                ),
            }
        )

        for _, row in candidate_rows.iterrows():
            hap_rows.append(
                {
                    "haplotype_id": hap_id,
                    "sha256": digest,
                    **row.to_dict(),
                    "is_haplotype_representative": (
                        row["protein_id"]
                        == representative_id
                    ),
                }
            )

    SeqIO.write(
        hap_records,
        out / "mcrA_exact_haplotypes_v01.faa",
        "fasta",
    )
    pd.DataFrame(hap_rows).to_csv(
        out / "mcrA_haplotype_member_map_v01.tsv",
        sep="\t",
        index=False,
    )
    pd.DataFrame(hap_summary_rows).to_csv(
        out / "mcrA_haplotype_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    all_copy_counts = (
        mcrA.groupby("analysis_id")
        .size()
        .rename("all_mcrA_copies")
    )
    strict_copy_counts = (
        strict.groupby("analysis_id")
        .size()
        .rename("strict_mcrA_copies")
    )
    copy_table = metadata.merge(
        all_copy_counts,
        on="analysis_id",
        how="left",
    ).merge(
        strict_copy_counts,
        on="analysis_id",
        how="left",
    )
    copy_table[
        ["all_mcrA_copies", "strict_mcrA_copies"]
    ] = copy_table[
        ["all_mcrA_copies", "strict_mcrA_copies"]
    ].fillna(0).astype(int)
    copy_table.to_csv(
        out / "mcrA_copy_number_by_genome_v01.tsv",
        sep="\t",
        index=False,
    )

    locus_counts = (
        loci["locus_type"]
        .value_counts()
        .rename_axis("locus_type")
        .reset_index(name="locus_count")
    )
    locus_counts.to_csv(
        out / "mcr_locus_type_counts_v01.tsv",
        sep="\t",
        index=False,
    )

    metrics = [
        ("input_genomes", len(metadata)),
        ("curated_passing_mcr_proteins", len(protein_calls)),
        ("mcrDG_fusion_proteins", len(fusion_rows)),
        ("fusion_aware_mcr_loci", len(loci)),
        ("all_assigned_mcrA", len(mcrA)),
        ("genomes_with_assigned_mcrA", mcrA["analysis_id"].nunique()),
        ("strict_full_length_mcrA", len(strict)),
        (
            "genomes_with_strict_full_length_mcrA",
            strict["analysis_id"].nunique(),
        ),
        ("excluded_mcrA", len(excluded)),
        ("exact_mcrA_haplotypes", len(hap_records)),
        (
            "genomes_with_two_or_more_assigned_mcrA",
            int((all_copy_counts >= 2).sum()),
        ),
        (
            "genomes_with_two_or_more_strict_mcrA",
            int((strict_copy_counts >= 2).sum()),
        ),
    ]
    write_metric_table(
        out / "phase5a_curation_summary_v01.tsv",
        metrics,
    )

    for key, value in metrics:
        print(f"{key}: {value}")
    print("\nMCR locus types:")
    print(locus_counts.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
