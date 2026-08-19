#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

TRIPLE = ["OG0001650", "OG0000234", "OG0000155"]
FOUR = [*TRIPLE, "OG0002535"]
QUALITY = {"HQ_ANALYSIS_90_5": 3, "MQ_ANALYSIS_70_10": 2, "BELOW_MQ": 1}
EXPECTED = {
    "occurrences": 127,
    "genomes": 108,
    "clusters": 38,
    "linked_occurrences": 16,
    "linked_clusters": 8,
    "controls": 30,
    "gap_min": 1270,
    "gap_max": 1663,
}


def read_tsv(path: Path, dtype=None) -> pd.DataFrame:
    if not path.is_file():
        raise SystemExit(f"Required input missing: {path}")
    return pd.read_csv(path, sep="\t", dtype=dtype, keep_default_na=False)


def b(value) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def write_metrics(path: Path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(rows)


def rc(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def attrs(text: str) -> dict[str, str]:
    out = {}
    for field in text.split(";"):
        if "=" in field:
            key, value = field.split("=", 1)
            out[key.strip()] = value.strip()
    return out


def parse_gff(path: Path, analysis_id: str) -> pd.DataFrame:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            a = attrs(fields[8])
            ident = next((a.get(k, "") for k in ("ID", "protein_id", "Name", "Parent") if a.get(k, "")), "")
            rows.append({
                "analysis_id": analysis_id,
                "contig_id": fields[0],
                "gene_start": int(fields[3]),
                "gene_end": int(fields[4]),
                "gene_strand": fields[6],
                "gff_identifier": ident,
            })
    table = pd.DataFrame(rows)
    if table.empty:
        raise RuntimeError(f"No CDS features in {path}")
    table = table.sort_values(["contig_id", "gene_start", "gene_end"]).reset_index(drop=True)
    table["contig_CDS_ordinal"] = table.groupby("contig_id").cumcount() + 1
    table["ordinal_protein_id"] = table["contig_id"].astype(str) + "_" + table["contig_CDS_ordinal"].astype(str)
    return table


def load_genes(path: Path, wanted: set[str]) -> dict[str, str]:
    out = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            candidates = {record.id, record.name}
            candidates.update(token for token in re.split(r"[\s|;,]+", record.description) if token)
            for protein_id in candidates & wanted:
                out[protein_id] = str(record.seq).upper().replace("-", "")
    return out


def occurrences(sequence: str, query: str) -> list[int]:
    out, start = [], 0
    while True:
        pos = sequence.find(query, start)
        if pos < 0:
            break
        out.append(pos)
        start = pos + 1
    return out


def resolve_contig(fasta: Path, anchors: dict[str, str], expected: dict[str, tuple[int, int, str]], minimum: int):
    rows = []
    with fasta.open("r", encoding="utf-8", errors="replace") as handle:
        for idx, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
            seq = str(record.seq).upper()
            hits = []
            for pid, gene in anchors.items():
                for pos in occurrences(seq, gene):
                    hits.append((pid, "+", pos + 1, pos + len(gene)))
                rgene = rc(gene)
                for pos in occurrences(seq, rgene):
                    hits.append((pid, "-", pos + 1, pos + len(gene)))
            distinct = {h[0] for h in hits}
            if not distinct:
                continue
            coordinate = 0
            details = []
            for pid in distinct:
                if pid not in expected:
                    continue
                es, ee, estrand = expected[pid]
                exact = [h for h in hits if h[0] == pid and abs(h[2] - es) <= 3 and abs(h[3] - ee) <= 3 and h[1] == estrand]
                if exact:
                    coordinate += 1
                    h = exact[0]
                    details.append(f"{pid}:{h[2]}-{h[3]}({h[1]})")
            rows.append({
                "record_index": idx,
                "record_id": record.id,
                "full_header": record.description,
                "sequence": seq,
                "anchor_count": len(distinct),
                "coordinate_match_count": coordinate,
                "anchor_protein_ids": ";".join(sorted(distinct)),
                "coordinate_details": ";".join(details),
            })
    if not rows:
        raise RuntimeError(f"No anchor match in {fasta}")
    table = pd.DataFrame(rows)
    max_anchor = int(table["anchor_count"].max())
    if max_anchor < minimum:
        raise RuntimeError(f"Only {max_anchor} anchors in {fasta}; minimum={minimum}")
    best = table[table["anchor_count"].eq(max_anchor)].copy()
    max_coord = int(best["coordinate_match_count"].max())
    best = best[best["coordinate_match_count"].eq(max_coord)]
    if len(best) != 1:
        raise RuntimeError(f"Ambiguous anchor match in {fasta}; best={len(best)}")
    row = best.iloc[0]
    audit = row.drop(labels=["sequence"]).to_frame().T
    return str(row["sequence"]), int(row["record_index"]), str(row["record_id"]), str(row["full_header"]), audit


def gap(a_start, a_end, b_start, b_end):
    if a_end < b_start:
        return a_end + 1, b_start - 1
    if b_end < a_start:
        return b_end + 1, a_start - 1
    raise RuntimeError("Expected non-overlapping genes")


def oriented(seq: str, start: int, end: int, strand: str) -> str:
    if start > end:
        return ""
    current = seq[start - 1:end]
    return current if strand == "+" else rc(current)


def select_reps(table: pd.DataFrame) -> pd.DataFrame:
    current = table.copy()
    current["quality_score"] = current["checkm2_quality_tier"].map(QUALITY).fillna(0)
    current["context_score"] = current["is_MCR_context_representative"].map(b).astype(int)
    current["genome_score"] = current["is_genome_representative"].map(b).astype(int)
    current["comp"] = pd.to_numeric(current["checkm2_completeness"], errors="coerce")
    current["contam"] = pd.to_numeric(current["checkm2_contamination"], errors="coerce")
    current["span"] = pd.to_numeric(current["triple_span_bp"], errors="coerce")
    return (current.sort_values(
        ["cluster_id", "quality_score", "context_score", "genome_score", "comp", "contam", "span", "analysis_id", "contig_id"],
        ascending=[True, False, False, False, False, True, True, True, True],
    ).groupby("cluster_id", as_index=False, sort=True).head(1).sort_values("cluster_id").reset_index(drop=True))


def longest_repeat(left: str, right: str, minimum=6, maximum=30):
    left, right = left.upper(), right.upper()
    for length in range(maximum, minimum - 1, -1):
        left_kmers = {left[i:i+length] for i in range(max(0, len(left)-length+1)) if "N" not in left[i:i+length]}
        for i in range(max(0, len(right)-length+1)):
            kmer = right[i:i+length]
            if "N" not in kmer and kmer in left_kmers:
                return length, kmer
    return 0, ""


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--context-flank-genes", type=int, default=5)
    parser.add_argument("--nonlinked-flank-bp", type=int, default=2000)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    pg = analysis / "20_rumen_pangenome"
    p10j = pg / "12_linked_cassette_origin"
    p10e = pg / "07_MCR_candidate_neighborhoods"
    out = pg / "13_HypA_recruitment_junction"
    qa, inp, context, nuc, phylo = [out / p for p in ("00_QA", "01_inputs", "02_recipient_context", "03_nucleotide_sequences", "04_phylogeny")]
    for directory in (qa, inp, context, nuc, phylo):
        directory.mkdir(parents=True, exist_ok=True)

    paths = {
        "occ": p10j / "02_global_context/global_four_gene_cassette_occurrences_v01.tsv",
        "four": p10j / "02_global_context/four_family_all_protein_instances_v01.tsv.gz",
        "manifest": pg / "00_manifest/rumen447_master_manifest_v01.tsv",
        "protein_map": pg / "04_orthogroups/02_family_matrices/protein_to_family_map_v01.tsv.gz",
        "candidate": p10e / "01_family_instances/candidate_protein_MCR_linkage_instances_v01.tsv.gz",
        "neighborhood": p10e / "02_MCR_neighborhoods/MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz",
        "registry": pg / "11_MCRII_locus_transfer/01_inputs/MCRII_15_locus_representatives_v01.tsv",
        "mcrab": pg / "11_MCRII_locus_transfer/03_phylogeny/MCRII_15_McrAB_tree_v01.treefile",
        "species": analysis / "10_target_mcr_evolution/01_inputs/Methanobrevibacter146_rooted_from_family_stem_v01.treefile",
    }
    for path in paths.values():
        if not path.is_file():
            raise SystemExit(f"Required input missing: {path}")

    occ = read_tsv(paths["occ"])
    four = read_tsv(paths["four"], dtype=str)
    manifest = read_tsv(paths["manifest"], dtype=str)
    pmap = read_tsv(paths["protein_map"], dtype=str)
    candidate = read_tsv(paths["candidate"], dtype=str)
    neighborhoods = read_tsv(paths["neighborhood"], dtype=str)
    registry = read_tsv(paths["registry"], dtype=str)

    occ = occ.merge(manifest[[
        "analysis_id", "cluster_id", "assigned_species", "checkm2_quality_tier", "checkm2_completeness", "checkm2_contamination",
        "is_genome_representative", "is_MCR_context_representative", "prodigal_genes_fna", "prodigal_gff", "preferred_genome_fasta"
    ]], on=["analysis_id", "cluster_id", "assigned_species"], how="left", validate="many_to_one")

    frozen = {
        "occurrences": len(occ),
        "genomes": occ["analysis_id"].nunique(),
        "clusters": occ["cluster_id"].nunique(),
        "linked_occurrences": int(occ["MCRII_linked_cassette"].map(b).sum()),
        "linked_clusters": occ.loc[occ["MCRII_linked_cassette"].map(b), "cluster_id"].nunique(),
    }
    for key, value in frozen.items():
        if value != EXPECTED[key]:
            raise SystemExit(f"Frozen metric changed for {key}: {value} != {EXPECTED[key]}")

    family_by_protein = dict(zip(pmap["protein_id"], pmap["family_id"]))
    four_idx = four.set_index("protein_id")
    gff_cache = {}
    context_rows = []
    flank_n = args.context_flank_genes

    for _, row in occ.iterrows():
        aid = row["analysis_id"]
        if aid not in gff_cache:
            gff_cache[aid] = parse_gff(Path(row["prodigal_gff"]), aid)
        contig = gff_cache[aid][gff_cache[aid]["contig_id"].eq(row["contig_id"])].copy()
        if contig.empty:
            raise RuntimeError(f"Contig absent from GFF: {row['contig_id']}")
        triple_ids = [row[f"{fam}_protein_id"] for fam in TRIPLE]
        subset = four[four["protein_id"].isin(triple_ids)]
        if len(subset) != 3:
            raise RuntimeError("Triple proteins not unique")
        ords = pd.to_numeric(subset["contig_CDS_ordinal"], errors="raise").astype(int)
        lo, hi = int(ords.min()), int(ords.max())
        lower = contig[contig["contig_CDS_ordinal"].between(max(1, lo-flank_n), lo-1)].copy()
        upper = contig[contig["contig_CDS_ordinal"].between(hi+1, hi+flank_n)].copy()
        for table in (lower, upper):
            table["protein_id"] = table["ordinal_protein_id"]
            table["family_id"] = table["protein_id"].map(family_by_protein).fillna("NO_FAMILY")
        if row["triple_strand"] == "+":
            five = lower.sort_values("contig_CDS_ordinal", ascending=False)
            three = upper.sort_values("contig_CDS_ordinal")
        else:
            five = upper.sort_values("contig_CDS_ordinal")
            three = lower.sort_values("contig_CDS_ordinal", ascending=False)
        five_f = five["family_id"].tolist()
        three_f = three["family_id"].tolist()
        context_rows.append({
            **row.to_dict(),
            "triple_minimum_CDS_ordinal": lo,
            "triple_maximum_CDS_ordinal": hi,
            "five_prime_flank_family_signature": "|".join(five_f),
            "three_prime_flank_family_signature": "|".join(three_f),
            "five_prime_immediate_family": five_f[0] if five_f else "CONTIG_EDGE",
            "three_prime_immediate_family": three_f[0] if three_f else "CONTIG_EDGE",
            "HypA_within_5_CDS_of_OG0001650_5prime": "OG0002535" in five_f,
        })

    contexts = pd.DataFrame(context_rows)
    contexts.to_csv(context / "global_triple_flanking_contexts_v01.tsv.gz", sep="\t", index=False, compression="gzip")
    linked = contexts[contexts["MCRII_linked_cassette"].map(b)].copy()
    linked_cluster_set = set(linked["cluster_id"])
    controls_all = contexts[
        ~contexts["MCRII_linked_cassette"].map(b)
        & ~contexts["cluster_id"].isin(linked_cluster_set)
    ].copy()
    linked_reps = select_reps(linked)
    control_reps = select_reps(controls_all)
    if len(linked_reps) != 8 or len(control_reps) != 30:
        raise SystemExit(f"Representative counts changed: linked={len(linked_reps)}, controls={len(control_reps)}")
    pd.concat([
        linked_reps.assign(context_group="MCRII_LINKED"),
        control_reps.assign(context_group="NONLINKED_TRIPLE_CONTROL"),
    ], ignore_index=True).to_csv(context / "global_triple_context_cluster_representatives_v01.tsv", sep="\t", index=False)

    linked_hypa = candidate[
        candidate["family_id"].eq("OG0002535") & candidate["MCR_lineage"].eq("MCRII") & candidate["within_5kb_MCR_locus"].map(b)
    ][["protein_id", "analysis_id", "cluster_id", "MCR_locus_id"]].drop_duplicates("protein_id")
    if len(linked_hypa) != 16:
        raise SystemExit(f"Expected 16 linked HypA mappings; observed={len(linked_hypa)}")
    mcrb = neighborhoods[
        neighborhoods["MCR_locus_id"].isin(set(linked_hypa["MCR_locus_id"])) & neighborhoods["MCR_gene_name"].eq("mcrB")
    ][["MCR_locus_id", "protein_id", "gene_start", "gene_end", "gene_strand", "contig_id"]].rename(columns={
        "protein_id": "mcrB_protein_id", "gene_start": "mcrB_start", "gene_end": "mcrB_end", "gene_strand": "mcrB_strand", "contig_id": "mcrB_contig_id"
    })
    if len(mcrb) != 16:
        raise SystemExit(f"Expected 16 mcrB anchors; observed={len(mcrb)}")
    linked = linked.merge(linked_hypa.rename(columns={"protein_id": "OG0002535_protein_id"}), on=["OG0002535_protein_id", "analysis_id", "cluster_id"], how="left", validate="one_to_one").merge(mcrb, on="MCR_locus_id", how="left", validate="one_to_one")

    seq_rows, audit_rows = [], []
    all_records = defaultdict(list)
    for _, row in linked.iterrows():
        anchor_ids = {row[f"{fam}_protein_id"] for fam in FOUR} | {row["mcrB_protein_id"]}
        genes = load_genes(Path(row["prodigal_genes_fna"]), anchor_ids)
        if len(genes) != 5:
            raise RuntimeError(f"Missing anchors for {row['analysis_id']}: {sorted(anchor_ids-set(genes))}")
        expected = {}
        for fam in FOUR:
            pid = row[f"{fam}_protein_id"]
            current = four_idx.loc[pid]
            expected[pid] = (int(current["gene_start"]), int(current["gene_end"]), current["gene_strand"])
        expected[row["mcrB_protein_id"]] = (int(row["mcrB_start"]), int(row["mcrB_end"]), row["mcrB_strand"])
        contig, ridx, rid, header, audit = resolve_contig(Path(row["preferred_genome_fasta"]), genes, expected, 5)
        audit["analysis_id"] = row["analysis_id"]
        audit["cluster_id"] = row["cluster_id"]
        audit["MCR_locus_id"] = row["MCR_locus_id"]
        audit_rows.extend(audit.to_dict(orient="records"))
        hypa = four_idx.loc[row["OG0002535_protein_id"]]
        og1650 = four_idx.loc[row["OG0001650_protein_id"]]
        hs, he = int(hypa["gene_start"]), int(hypa["gene_end"])
        os_, oe = int(og1650["gene_start"]), int(og1650["gene_end"])
        bs, be = int(row["mcrB_start"]), int(row["mcrB_end"])
        strand = row["mcrB_strand"]
        j1s, j1e = gap(os_, oe, hs, he)
        j2s, j2e = gap(hs, he, bs, be)
        j1 = oriented(contig, j1s, j1e, strand)
        j2 = oriented(contig, j2s, j2e, strand)
        triple = "".join(genes[row[f"{fam}_protein_id"]] for fam in TRIPLE)
        hypa_cds, mcrb_cds = genes[row["OG0002535_protein_id"]], genes[row["mcrB_protein_id"]]
        starts = [int(four_idx.loc[row[f"{fam}_protein_id"], "gene_start"]) for fam in FOUR] + [bs]
        ends = [int(four_idx.loc[row[f"{fam}_protein_id"], "gene_end"]) for fam in FOUR] + [be]
        seg_start, seg_end = max(1, min(starts)-500), min(len(contig), max(ends)+500)
        full = oriented(contig, seg_start, seg_end, strand)
        normalized = contig if strand == "+" else rc(contig)
        nhs = hs if strand == "+" else len(contig)-he+1
        nhe = he if strand == "+" else len(contig)-hs+1
        left = normalized[max(0, nhs-101):nhs-1]
        right = normalized[nhe:min(len(normalized), nhe+100)]
        rep_len, rep_seq = longest_repeat(left, right)
        sid = f"{row['cluster_id']}|{row['analysis_id']}"
        record = {
            "sequence_id": sid, "cluster_id": row["cluster_id"], "analysis_id": row["analysis_id"], "assigned_species": row["assigned_species"], "MCR_locus_id": row["MCR_locus_id"],
            "resolved_record_index": ridx, "resolved_record_id": rid, "resolved_full_header": header, "mcrB_orientation": strand,
            "triple_HypA_intergenic_length_bp": len(j1), "HypA_mcrB_intergenic_length_bp": len(j2), "full_segment_length_bp": len(full),
            "longest_HypA_flanking_direct_repeat_bp": rep_len, "direct_repeat_candidate": rep_seq,
            "triple_HypA_intergenic_sha256": hashlib.sha256(j1.encode()).hexdigest(), "HypA_mcrB_intergenic_sha256": hashlib.sha256(j2.encode()).hexdigest(),
            "triple_concat_cds": triple, "triple_HypA_intergenic": j1, "HypA_cds": hypa_cds, "HypA_mcrB_intergenic": j2, "mcrB_cds": mcrb_cds, "full_linked_segment": full,
        }
        seq_rows.append(record)
        for name, sequence in (("triple_concat_cds", triple), ("triple_HypA_intergenic", j1), ("HypA_cds", hypa_cds), ("HypA_mcrB_intergenic", j2), ("mcrB_cds", mcrb_cds), ("full_linked_segment", full)):
            all_records[name].append(SeqRecord(Seq(sequence), id=sid, description=f"species={row['assigned_species'] or 'Unclassified'}"))

    linked_seq = pd.DataFrame(seq_rows)
    linked_seq.drop(columns=["triple_concat_cds", "triple_HypA_intergenic", "HypA_cds", "HypA_mcrB_intergenic", "mcrB_cds", "full_linked_segment"]).to_csv(nuc / "linked_16_junction_sequence_registry_v01.tsv", sep="\t", index=False)
    pd.DataFrame(audit_rows).to_csv(qa / "linked_16_sequence_anchor_contig_audit_v01.tsv", sep="\t", index=False)
    gaps = pd.to_numeric(linked_seq["triple_HypA_intergenic_length_bp"], errors="raise")
    if int(gaps.min()) != 1270 or int(gaps.max()) != 1663:
        raise SystemExit(f"Linked gap range changed: {gaps.min()}-{gaps.max()}")

    quality = linked[["analysis_id", "cluster_id", "checkm2_quality_tier", "checkm2_completeness", "checkm2_contamination", "is_genome_representative", "is_MCR_context_representative"]].drop_duplicates()
    rep = linked_seq.merge(quality, on=["analysis_id", "cluster_id"], how="left", validate="one_to_one")
    rep["q"] = rep["checkm2_quality_tier"].map(QUALITY).fillna(0)
    rep["ctx"] = rep["is_MCR_context_representative"].map(b).astype(int)
    rep["gr"] = rep["is_genome_representative"].map(b).astype(int)
    rep["comp"] = pd.to_numeric(rep["checkm2_completeness"], errors="coerce")
    rep["contam"] = pd.to_numeric(rep["checkm2_contamination"], errors="coerce")
    rep = rep.sort_values(["cluster_id", "q", "ctx", "gr", "comp", "contam", "analysis_id"], ascending=[True, False, False, False, False, True, True]).groupby("cluster_id", as_index=False).head(1).sort_values("cluster_id").reset_index(drop=True)
    if len(rep) != 8:
        raise SystemExit("Failed to select 8 linked representatives")
    rep.drop(columns=["triple_concat_cds", "triple_HypA_intergenic", "HypA_cds", "HypA_mcrB_intergenic", "mcrB_cds", "full_linked_segment"]).to_csv(inp / "linked_8_nucleotide_representatives_v01.tsv", sep="\t", index=False)

    for name, records in all_records.items():
        with (nuc / f"linked_16_{name}_v01.fna").open("w", encoding="utf-8") as handle:
            SeqIO.write(records, handle, "fasta")
        with (phylo / f"linked_8_{name}_v01.fna").open("w", encoding="utf-8") as handle:
            SeqIO.write([SeqRecord(Seq(row[name]), id=row["cluster_id"], description=f"analysis={row['analysis_id']}") for _, row in rep.iterrows()], handle, "fasta")

    control_rows, control_records, control_audit = [], [], []
    for _, row in control_reps.iterrows():
        anchor_ids = {row[f"{fam}_protein_id"] for fam in TRIPLE}
        genes = load_genes(Path(row["prodigal_genes_fna"]), anchor_ids)
        expected = {}
        for fam in TRIPLE:
            pid = row[f"{fam}_protein_id"]
            current = four_idx.loc[pid]
            expected[pid] = (int(current["gene_start"]), int(current["gene_end"]), current["gene_strand"])
        contig, ridx, rid, header, audit = resolve_contig(Path(row["preferred_genome_fasta"]), genes, expected, 3)
        audit["analysis_id"] = row["analysis_id"]
        audit["cluster_id"] = row["cluster_id"]
        control_audit.extend(audit.to_dict(orient="records"))
        og = four_idx.loc[row["OG0001650_protein_id"]]
        start, end, strand = int(og["gene_start"]), int(og["gene_end"]), og["gene_strand"]
        flank_bp = args.nonlinked_flank_bp
        if strand == "+":
            fs, fe = max(1, start-flank_bp), start-1
            flank = rc(contig[fs-1:fe])
        else:
            fs, fe = end+1, min(len(contig), end+flank_bp)
            flank = contig[fs-1:fe]
        control_rows.append({
            "sequence_id": row["cluster_id"], "cluster_id": row["cluster_id"], "analysis_id": row["analysis_id"], "assigned_species": row["assigned_species"],
            "resolved_record_index": ridx, "resolved_record_id": rid, "resolved_full_header": header, "OG0001650_strand": strand, "flank_length_bp": len(flank),
            "five_prime_immediate_family": row["five_prime_immediate_family"], "five_prime_flank_family_signature": row["five_prime_flank_family_signature"],
        })
        control_records.append(SeqRecord(Seq(flank), id=row["cluster_id"], description=f"analysis={row['analysis_id']}"))
    pd.DataFrame(control_rows).to_csv(context / "nonlinked_30_OG0001650_5prime_flank_registry_v01.tsv", sep="\t", index=False)
    pd.DataFrame(control_audit).to_csv(qa / "nonlinked_30_sequence_anchor_contig_audit_v01.tsv", sep="\t", index=False)
    with (nuc / "nonlinked_30_OG0001650_5prime_flanks_v01.fna").open("w", encoding="utf-8") as handle:
        SeqIO.write(control_records, handle, "fasta")
    with (nuc / "OG0001650_5prime_sites_linked8_control30_v01.fna").open("w", encoding="utf-8") as handle:
        SeqIO.write([
            *[SeqRecord(Seq(row["triple_HypA_intergenic"]), id="LINKED__" + row["cluster_id"], description=f"analysis={row['analysis_id']}") for _, row in rep.iterrows()],
            *[SeqRecord(record.seq, id="CONTROL__" + record.id, description=record.description) for record in control_records],
        ], handle, "fasta")

    (inp / "MCRII_15_McrAB_tree_v01.treefile").write_bytes(paths["mcrab"].read_bytes())
    (inp / "Methanobrevibacter146_species_tree_v01.treefile").write_bytes(paths["species"].read_bytes())
    registry[["cluster_id", "species_tree_tip", "GTDB_species", "linked_HypA_present"]].to_csv(inp / "linked_cluster_species_tree_mapping_v01.tsv", sep="\t", index=False)

    qa_rows = [
        *frozen.items(),
        ("global_context_rows", len(contexts)),
        ("linked_nucleotide_occurrences", len(linked_seq)),
        ("linked_nucleotide_representatives", len(rep)),
        ("nonlinked_control_representatives", len(control_reps)),
        ("linked_triple_HypA_gap_min_bp", int(gaps.min())),
        ("linked_triple_HypA_gap_max_bp", int(gaps.max())),
        ("linked_direct_repeat_candidates_ge6bp", int(pd.to_numeric(linked_seq["longest_HypA_flanking_direct_repeat_bp"], errors="coerce").ge(6).sum())),
    ]
    write_metrics(qa / "phase10k_input_QA_v01.tsv", qa_rows)
    checks = {
        "all_127_contexts_reconstructed": len(contexts) == 127,
        "all_16_linked_contigs_resolved": len(linked_seq) == 16,
        "eight_linked_cluster_representatives": len(rep) == 8,
        "thirty_nonlinked_cluster_controls": len(control_reps) == 30,
        "linked_gap_range_frozen": int(gaps.min()) == 1270 and int(gaps.max()) == 1663,
        "all_intergenic_sequences_nonempty": linked_seq["triple_HypA_intergenic_length_bp"].gt(0).all() and linked_seq["HypA_mcrB_intergenic_length_bp"].gt(0).all(),
    }
    check_table = pd.DataFrame([{"check": key, "passed": bool(value)} for key, value in checks.items()])
    check_table.to_csv(qa / "phase10k_input_expected_checks_v01.tsv", sep="\t", index=False)
    if not check_table["passed"].all():
        raise SystemExit("Phase 10K input checks failed: " + ", ".join(check_table.loc[~check_table["passed"], "check"]))
    print("Phase 10K input QA:")
    for metric, value in qa_rows:
        print(f"{metric}: {value}")
    print("\n[DONE] Recipient contexts and linked nucleotide junctions were prepared.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
