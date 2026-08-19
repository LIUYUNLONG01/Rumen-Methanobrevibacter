#!/usr/bin/env python3
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd

ORDER = {"mcrB": 0, "mcrD": 1, "mcrC": 2, "mcrG": 3, "mcrA": 4}
CORE = {"mcrA", "mcrB", "mcrG"}
FULL = {"mcrA", "mcrB", "mcrG", "mcrC", "mcrD"}


def split_clusters(group: pd.DataFrame, max_span: int):
    group = group.sort_values("gene_start")
    clusters, current = [], []
    start = end = None
    for idx, row in group.iterrows():
        a, b = int(row["gene_start"]), int(row["gene_end"])
        if start is None:
            current, start, end = [idx], a, b
        elif max(end, b) - start <= max_span:
            current.append(idx)
            end = max(end, b)
        else:
            clusters.append(group.loc[current].copy())
            current, start, end = [idx], a, b
    if current:
        clusters.append(group.loc[current].copy())
    return clusters


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--max-operon-span-bp", type=int, default=25000)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "05_mcr_extraction_v2_unique_ids"
    hits = pd.read_csv(
        root / "04_mcr_hits" / "assigned_mcr_hits_v03.tsv",
        sep="\t", dtype=str, keep_default_na=False,
    )
    manifest = pd.read_csv(
        analysis / "01_manifest" / "MCR_input_manifest_snapshot_v10_v01.tsv",
        sep="\t", dtype=str, keep_default_na=False,
    )
    out = root / "05_operon_summary"
    out.mkdir(parents=True, exist_ok=True)

    for column in ("gene_start", "gene_end", "score_over_threshold"):
        hits[column] = pd.to_numeric(hits[column], errors="coerce")
    if hits[["gene_start", "gene_end"]].isna().any().any():
        raise SystemExit("Assigned hits contain missing coordinates")

    cluster_rows, member_rows = [], []
    counters = defaultdict(int)

    for (analysis_id, contig_id), group in hits.groupby(
        ["analysis_id", "contig_id"]
    ):
        for cluster in split_clusters(group, args.max_operon_span_bp):
            counters[analysis_id] += 1
            cid = f"{analysis_id}__MCRCLUSTER{counters[analysis_id]:04d}"
            genes = set(cluster["gene"])
            ordered = cluster.sort_values("gene_start")
            ranks = [ORDER.get(gene, 99) for gene in ordered["gene"]]
            canonical = (
                ranks == sorted(ranks)
                or ranks == sorted(ranks, reverse=True)
            )
            if FULL.issubset(genes):
                status = "FULL_BDCGA"
            elif CORE.issubset(genes):
                status = "CORE_ABG"
            else:
                status = "MCRA_ONLY_OR_FRAGMENT"

            counts = cluster["gene"].value_counts().to_dict()
            cluster_rows.append({
                "cluster_id": cid,
                "analysis_id": analysis_id,
                "contig_id": contig_id,
                "cluster_start": int(cluster["gene_start"].min()),
                "cluster_end": int(cluster["gene_end"].max()),
                "cluster_span_bp": (
                    int(cluster["gene_end"].max())
                    - int(cluster["gene_start"].min()) + 1
                ),
                "cluster_status": status,
                "genes_present": ",".join(
                    sorted(genes, key=lambda gene: ORDER.get(gene, 99))
                ),
                "observed_gene_order": ",".join(ordered["gene"]),
                "canonical_order_either_strand": canonical,
                "partial_gene_count": int(
                    sum(cluster["partial_code"].astype(str) != "00")
                ),
                **{
                    f"n_{gene}": counts.get(gene, 0)
                    for gene in ("mcrA", "mcrB", "mcrG", "mcrC", "mcrD")
                },
            })
            for _, row in cluster.iterrows():
                member = row.to_dict()
                member["cluster_id"] = cid
                member_rows.append(member)

    clusters = pd.DataFrame(cluster_rows)
    members = pd.DataFrame(member_rows)
    clusters.to_csv(
        out / "mcr_cluster_summary_v03.tsv",
        sep="\t", index=False,
    )
    members.to_csv(
        out / "mcr_cluster_members_v03.tsv",
        sep="\t", index=False,
    )

    genome_rows = []
    for _, source in manifest.iterrows():
        aid = source["analysis_id"]
        ghits = hits[hits["analysis_id"] == aid]
        gclusters = clusters[clusters["analysis_id"] == aid]
        counts = ghits["gene"].value_counts().to_dict()
        full_n = int((gclusters["cluster_status"] == "FULL_BDCGA").sum())
        core_n = int(
            gclusters["cluster_status"].isin(["FULL_BDCGA", "CORE_ABG"]).sum()
        )
        if full_n:
            status = "FULL_BDCGA"
        elif core_n:
            status = "CORE_ABG"
        elif counts.get("mcrA", 0):
            status = "MCRA_PRESENT_FRAGMENTED"
        elif sum(counts.values()):
            status = "OTHER_MCR_SUBUNITS_ONLY"
        else:
            status = "NO_MCR_HIT"

        genome_rows.append({
            **source.to_dict(),
            "mcr_genome_status": status,
            "full_BDCGA_clusters": full_n,
            "core_ABG_clusters": core_n,
            "total_mcr_clusters": len(gclusters),
            **{
                f"n_{gene}_hits": counts.get(gene, 0)
                for gene in ("mcrA", "mcrB", "mcrG", "mcrC", "mcrD")
            },
        })

    genome_summary = pd.DataFrame(genome_rows)
    genome_summary.to_csv(
        out / "genome_level_mcr_summary_v03.tsv",
        sep="\t", index=False,
    )
    status_counts = (
        genome_summary["mcr_genome_status"]
        .value_counts()
        .rename_axis("mcr_genome_status")
        .reset_index(name="genome_count")
    )
    status_counts.to_csv(
        out / "mcr_genome_status_counts_v03.tsv",
        sep="\t", index=False,
    )
    print(status_counts.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
