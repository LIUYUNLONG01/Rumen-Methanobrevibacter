#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import csv
import itertools
import math
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO
from scipy.stats import fisher_exact, spearmanr

TREE_IDS = ["triple_concat_cds", "triple_HypA_intergenic", "HypA_cds", "HypA_mcrB_intergenic", "mcrB_cds"]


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


def bh_adjust(values: pd.Series) -> np.ndarray:
    p = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    if not valid.any():
        return out
    current = p[valid]
    order = np.argsort(current, kind="mergesort")
    ranked = current[order]
    n = len(ranked)
    adjusted = ranked * n / np.arange(1, n + 1, dtype=float)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    out[valid] = restored
    return out


def alignment_records(path: Path):
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise RuntimeError(f"Empty alignment: {path}")
    return [r.id for r in records], [str(r.seq).upper() for r in records]


def identity_summary(path: Path, label: str):
    ids, seqs = alignment_records(path)
    rows = []
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            valid = [(a, b_) for a, b_ in zip(seqs[i], seqs[j]) if a not in {"-", "N", "?"} and b_ not in {"-", "N", "?"}]
            identity = sum(a == b_ for a, b_ in valid) / len(valid) if valid else np.nan
            rows.append({"alignment_id": label, "sequence_1": ids[i], "sequence_2": ids[j], "comparable_sites": len(valid), "identity_fraction": identity})
    table = pd.DataFrame(rows)
    summary = {
        "alignment_id": label,
        "sequences": len(ids),
        "pairwise_identity_median": float(table["identity_fraction"].median()),
        "pairwise_identity_minimum": float(table["identity_fraction"].min()),
        "pairwise_identity_maximum": float(table["identity_fraction"].max()),
    }
    return table, summary


def conservation_windows(path: Path, window=200, step=50) -> pd.DataFrame:
    _, seqs = alignment_records(path)
    length = len(seqs[0])
    conservation = []
    for pos in range(length):
        bases = [seq[pos] for seq in seqs if seq[pos] not in {"-", "N", "?"}]
        if not bases:
            conservation.append(np.nan)
        else:
            conservation.append(Counter(bases).most_common(1)[0][1] / len(bases))
    rows = []
    for start in range(0, length, step):
        end = min(length, start + window)
        vals = np.asarray(conservation[start:end], dtype=float)
        valid = np.isfinite(vals)
        if not valid.any():
            continue
        rows.append({
            "alignment_start_1based": start + 1,
            "alignment_end_1based": end,
            "window_columns": end - start,
            "informative_columns": int(valid.sum()),
            "mean_consensus_fraction": float(np.nanmean(vals)),
            "fully_conserved_fraction": float(np.mean(vals[valid] == 1.0)),
        })
    return pd.DataFrame(rows)


def entropy_bits(seq: str) -> float:
    counts = Counter(seq)
    total = len(seq)
    return -sum((n / total) * math.log2(n / total) for n in counts.values())


def kmer_presence(sequences: list[str], k: int) -> dict[str, int]:
    out = Counter()
    for sequence in sequences:
        sequence = sequence.upper().replace("-", "")
        current = set()
        for i in range(max(0, len(sequence) - k + 1)):
            kmer = sequence[i:i+k]
            if "N" in kmer or entropy_bits(kmer) < 1.0:
                continue
            current.add(kmer)
        for kmer in current:
            out[kmer] += 1
    return dict(out)


def unrooted_splits(tree):
    tips = {tip.name for tip in tree.get_terminals()}
    out = set()
    for clade in tree.find_clades(order="preorder"):
        if clade is tree.root or clade.is_terminal():
            continue
        side = {tip.name for tip in clade.get_terminals()}
        other = tips - side
        if len(side) < 2 or len(other) < 2:
            continue
        if len(side) < len(other):
            canonical = side
        elif len(other) < len(side):
            canonical = other
        else:
            canonical = min([side, other], key=lambda x: tuple(sorted(x)))
        out.add(frozenset(canonical))
    return out


def normalized_rf(first, second):
    a, b_ = unrooted_splits(first), unrooted_splits(second)
    diff = a ^ b_
    denom = len(a) + len(b_)
    return {
        "tree1_splits": len(a),
        "tree2_splits": len(b_),
        "shared_splits": len(a & b_),
        "RF_symmetric_difference": len(diff),
        "normalized_RF": len(diff) / denom if denom else 0.0,
    }


def prune_tree(tree, clusters):
    out = copy.deepcopy(tree)
    for tip in list(out.get_terminals()):
        if tip.name not in clusters:
            out.prune(tip)
    return out


def prune_species(tree, mapping: pd.DataFrame, clusters):
    tip_to_cluster = dict(zip(mapping["species_tree_tip"], mapping["cluster_id"]))
    keep = {tip for tip, cluster in tip_to_cluster.items() if cluster in clusters}
    out = copy.deepcopy(tree)
    for tip in list(out.get_terminals()):
        if tip.name not in keep:
            out.prune(tip)
    for tip in out.get_terminals():
        tip.name = tip_to_cluster[tip.name]
    return out


def patristic(tree, order):
    matrix = np.zeros((len(order), len(order)), dtype=float)
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            d = tree.distance(order[i], order[j])
            matrix[i, j] = d
            matrix[j, i] = d
    return pd.DataFrame(matrix, index=order, columns=order)


def upper(matrix, order):
    arr = matrix.loc[order, order].to_numpy(dtype=float)
    return arr[np.triu_indices(len(order), k=1)]


def exact_permutation(first, second, order):
    x = upper(first, order)
    y = upper(second, order)
    observed = spearmanr(x, y).statistic
    exceed, total = 0, 0
    for permutation in itertools.permutations(order):
        current = upper(second, list(permutation))
        stat = spearmanr(x, current).statistic
        total += 1
        if np.isfinite(stat) and abs(stat) >= abs(observed):
            exceed += 1
    return {"patristic_Spearman_rho": float(observed), "exact_permutations": total, "exact_two_sided_p": exceed / total}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--kmer-min", type=int, default=6)
    parser.add_argument("--kmer-max", type=int, default=10)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    base = analysis / "20_rumen_pangenome/13_HypA_recruitment_junction"
    inp = base / "01_inputs"
    context = base / "02_recipient_context"
    nuc = base / "03_nucleotide_sequences"
    phylo = base / "04_phylogeny"
    junction = base / "05_junction_analysis"
    summary = base / "06_summary"
    qa = base / "00_QA"
    for directory in (junction, summary):
        directory.mkdir(parents=True, exist_ok=True)

    contexts = read_tsv(context / "global_triple_flanking_contexts_v01.tsv.gz")
    reps = read_tsv(context / "global_triple_context_cluster_representatives_v01.tsv")
    linked_registry = read_tsv(nuc / "linked_16_junction_sequence_registry_v01.tsv")
    linked_rep = read_tsv(inp / "linked_8_nucleotide_representatives_v01.tsv")
    mapping = read_tsv(inp / "linked_cluster_species_tree_mapping_v01.tsv", dtype=str)
    linked_clusters = set(linked_rep["cluster_id"])
    order = sorted(linked_clusters)
    if len(linked_clusters) != 8:
        raise SystemExit("Expected eight linked clusters")

    linked_contexts = contexts[contexts["MCRII_linked_cassette"].map(b)].copy()
    controls = reps[reps["context_group"].eq("NONLINKED_TRIPLE_CONTROL")].copy()
    context_summary = pd.DataFrame([
        {
            "context_group": "MCRII_LINKED_ALL16",
            "occurrences": len(linked_contexts),
            "ANI_clusters": linked_contexts["cluster_id"].nunique(),
            "unique_5prime_signatures": linked_contexts["five_prime_flank_family_signature"].nunique(),
            "unique_3prime_signatures": linked_contexts["three_prime_flank_family_signature"].nunique(),
            "HypA_within_5_CDS_fraction": float(linked_contexts["HypA_within_5_CDS_of_OG0001650_5prime"].map(b).mean()),
        },
        {
            "context_group": "NONLINKED_CONTROL30",
            "occurrences": len(controls),
            "ANI_clusters": controls["cluster_id"].nunique(),
            "unique_5prime_signatures": controls["five_prime_flank_family_signature"].nunique(),
            "unique_3prime_signatures": controls["three_prime_flank_family_signature"].nunique(),
            "HypA_within_5_CDS_fraction": float(controls["HypA_within_5_CDS_of_OG0001650_5prime"].map(b).mean()),
        },
    ])
    context_summary.to_csv(junction / "linked_vs_control_context_diversity_v01.tsv", sep="\t", index=False)
    neighbor_distribution = reps.groupby(["context_group", "five_prime_immediate_family"], as_index=False).agg(ANI_clusters=("cluster_id", "nunique"), occurrences=("analysis_id", "size")).sort_values(["context_group", "ANI_clusters", "five_prime_immediate_family"], ascending=[True, False, True])
    neighbor_distribution.to_csv(junction / "OG0001650_5prime_neighbor_distribution_v01.tsv", sep="\t", index=False)

    identity_tables, identity_summaries = [], []
    for sid in [*TREE_IDS, "full_linked_segment"]:
        table, current_summary = identity_summary(phylo / f"linked_8_{sid}_alignment_v01.fna", sid)
        identity_tables.append(table)
        identity_summaries.append(current_summary)
    pd.concat(identity_tables, ignore_index=True).to_csv(junction / "linked_sequence_pairwise_identities_v01.tsv", sep="\t", index=False)
    identity_summary_table = pd.DataFrame(identity_summaries)
    identity_summary_table.to_csv(junction / "linked_sequence_identity_summary_v01.tsv", sep="\t", index=False)
    windows = conservation_windows(phylo / "linked_8_full_linked_segment_alignment_v01.fna")
    windows.to_csv(junction / "linked_full_segment_sliding_conservation_v01.tsv", sep="\t", index=False)

    linked_sequences = [str(r.seq).upper() for r in SeqIO.parse(phylo / "linked_8_triple_HypA_intergenic_v01.fna", "fasta")]
    control_sequences = [str(r.seq).upper() for r in SeqIO.parse(nuc / "nonlinked_30_OG0001650_5prime_flanks_v01.fna", "fasta")]
    kmer_rows = []
    for k in range(args.kmer_min, args.kmer_max + 1):
        lp, cp = kmer_presence(linked_sequences, k), kmer_presence(control_sequences, k)
        for kmer in set(lp) | set(cp):
            l, c = int(lp.get(kmer, 0)), int(cp.get(kmer, 0))
            if l < 4 and c < 4:
                continue
            result = fisher_exact([[l, len(linked_sequences)-l], [c, len(control_sequences)-c]], alternative="two-sided")
            kmer_rows.append({
                "k": k, "kmer": kmer,
                "linked_present": l, "linked_absent": len(linked_sequences)-l,
                "control_present": c, "control_absent": len(control_sequences)-c,
                "linked_prevalence": l / len(linked_sequences),
                "control_prevalence": c / len(control_sequences),
                "prevalence_difference": l / len(linked_sequences) - c / len(control_sequences),
                "Fisher_p": result.pvalue,
            })
    kmer_table = pd.DataFrame(kmer_rows)
    if not kmer_table.empty:
        kmer_table["Fisher_q_BH"] = bh_adjust(kmer_table["Fisher_p"])
        kmer_table = kmer_table.sort_values(["Fisher_q_BH", "prevalence_difference", "k", "kmer"], ascending=[True, False, False, True])
    kmer_table.to_csv(junction / "linked_vs_control_kmer_enrichment_v01.tsv.gz", sep="\t", index=False, compression="gzip")

    trees = {sid: Phylo.read(phylo / f"linked_8_{sid}_tree_v01.treefile", "newick") for sid in TREE_IDS}
    trees["McrAB_protein"] = prune_tree(Phylo.read(inp / "MCRII_15_McrAB_tree_v01.treefile", "newick"), linked_clusters)
    trees["species"] = prune_species(Phylo.read(inp / "Methanobrevibacter146_species_tree_v01.treefile", "newick"), mapping, linked_clusters)
    for name, tree in trees.items():
        if {tip.name for tip in tree.get_terminals()} != linked_clusters:
            raise SystemExit(f"Tree tip mismatch: {name}")
    rows = []
    for a, bname in itertools.combinations(trees, 2):
        rf = normalized_rf(trees[a], trees[bname])
        exact = exact_permutation(patristic(trees[a], order), patristic(trees[bname], order), order)
        rows.append({"tree_1": a, "tree_2": bname, **rf, **exact})
    tree_table = pd.DataFrame(rows)
    tree_table.to_csv(junction / "junction_tree_congruence_v01.tsv", sep="\t", index=False)

    affinity_rows = []
    references = ["triple_concat_cds", "HypA_cds", "mcrB_cds", "McrAB_protein", "species"]
    for junction_name in ("triple_HypA_intergenic", "HypA_mcrB_intergenic"):
        current = []
        for ref in references:
            row = tree_table[((tree_table["tree_1"].eq(junction_name)) & (tree_table["tree_2"].eq(ref))) | ((tree_table["tree_2"].eq(junction_name)) & (tree_table["tree_1"].eq(ref)))].iloc[0]
            current.append({
                "junction_tree": junction_name,
                "reference_tree": ref,
                "normalized_RF": float(row["normalized_RF"]),
                "patristic_Spearman_rho": float(row["patristic_Spearman_rho"]),
                "exact_two_sided_p": float(row["exact_two_sided_p"]),
            })
        current = pd.DataFrame(current).sort_values(["normalized_RF", "patristic_Spearman_rho"], ascending=[True, False])
        current["affinity_rank"] = np.arange(1, len(current) + 1)
        affinity_rows.append(current)
    affinity = pd.concat(affinity_rows, ignore_index=True)
    affinity.to_csv(junction / "junction_history_affinity_v01.tsv", sep="\t", index=False)

    direct = linked_registry[["sequence_id", "cluster_id", "analysis_id", "longest_HypA_flanking_direct_repeat_bp", "direct_repeat_candidate"]].copy()
    direct.to_csv(junction / "HypA_boundary_direct_repeat_candidates_v01.tsv", sep="\t", index=False)

    top1 = affinity[affinity["junction_tree"].eq("triple_HypA_intergenic")].sort_values("affinity_rank").iloc[0]
    top2 = affinity[affinity["junction_tree"].eq("HypA_mcrB_intergenic")].sort_values("affinity_rank").iloc[0]
    significant_kmers = kmer_table[kmer_table["Fisher_q_BH"].le(0.05) & kmer_table["prevalence_difference"].gt(0)] if not kmer_table.empty else kmer_table
    ident = identity_summary_table.set_index("alignment_id")
    key_rows = [
        ("linked_occurrences", len(linked_registry)),
        ("linked_ANI_clusters", linked_registry["cluster_id"].nunique()),
        ("nonlinked_control_clusters", len(controls)),
        ("linked_unique_5prime_context_signatures", int(context_summary.loc[context_summary["context_group"].eq("MCRII_LINKED_ALL16"), "unique_5prime_signatures"].iloc[0])),
        ("control_unique_5prime_context_signatures", int(context_summary.loc[context_summary["context_group"].eq("NONLINKED_CONTROL30"), "unique_5prime_signatures"].iloc[0])),
        ("triple_HypA_intergenic_pairwise_identity_median", float(ident.loc["triple_HypA_intergenic", "pairwise_identity_median"])),
        ("HypA_mcrB_intergenic_pairwise_identity_median", float(ident.loc["HypA_mcrB_intergenic", "pairwise_identity_median"])),
        ("triple_HypA_junction_top_affinity", top1["reference_tree"]),
        ("triple_HypA_junction_top_affinity_RF", float(top1["normalized_RF"])),
        ("triple_HypA_junction_top_affinity_rho", float(top1["patristic_Spearman_rho"])),
        ("HypA_mcrB_junction_top_affinity", top2["reference_tree"]),
        ("HypA_mcrB_junction_top_affinity_RF", float(top2["normalized_RF"])),
        ("HypA_mcrB_junction_top_affinity_rho", float(top2["patristic_Spearman_rho"])),
        ("FDR_supported_linked_enriched_kmers", len(significant_kmers)),
        ("linked_occurrences_with_direct_repeat_candidate_ge10bp", int(pd.to_numeric(direct["longest_HypA_flanking_direct_repeat_bp"], errors="coerce").ge(10).sum())),
    ]
    write_metrics(summary / "phase10k_key_findings_v01.tsv", key_rows)

    interpretation = """# Phase 10K interpretation framework v01

Phase 10J showed that the three electron-transfer families are widespread and that their linked copies are polyphyletic. Only the linked HypA paralog is restricted to the MCRII-associated configuration. The four-gene region should therefore not be described as a preassembled mobile cassette unless the nucleotide junctions support a coherent transferred block.

The triple-HypA intergenic tree tests the upstream recruitment boundary. Affinity to HypA suggests that HypA carried its upstream regulatory sequence; affinity to the electron-transfer triple or species tree suggests a recipient-locus boundary. The HypA-mcrB interval tests the downstream boundary. Affinity to mcrB/McrAB supports retention of the recipient MCRII regulatory context, whereas affinity to HypA supports insertion of a larger HypA-bearing segment.

Linked-enriched 6-10 bp k-mers are candidate junction or regulatory motifs only. They are not validated BRE, TATA, target-site duplications or recombination motifs. Short exact repeats around HypA are also candidates; repeats below approximately 10 bp are expected by chance.

Two peripheral DDE-transposase-like proteins occur in one of eight linked ±20-kb neighborhoods, but none occurs in the four-gene core. A transposase-mediated mechanism is not established. Conserved junctions without core mobility genes would be compatible with homologous recombination at a conserved recipient site.
"""
    (summary / "phase10k_interpretation_framework_v01.md").write_text(interpretation, encoding="utf-8")

    qa_rows = [
        ("sequence_identity_alignments", len(identity_summary_table)),
        ("junction_tree_count", len(trees)),
        ("tree_pairwise_comparisons", len(tree_table)),
        ("exact_permutations_per_comparison", math.factorial(8)),
        ("junction_affinity_rows", len(affinity)),
        ("kmer_tests", len(kmer_table)),
        ("full_segment_conservation_windows", len(windows)),
    ]
    write_metrics(qa / "phase10k_HypA_recruitment_junction_QA_v01.tsv", qa_rows)
    checks = {
        "six_linked_alignments_summarized": len(identity_summary_table) == 6,
        "seven_eight_tip_trees_compared": len(trees) == 7,
        "all_21_tree_comparisons_complete": len(tree_table) == math.comb(7, 2),
        "all_exact_8factorial_tests_complete": tree_table["exact_permutations"].eq(math.factorial(8)).all(),
        "two_junction_affinity_sets": affinity["junction_tree"].nunique() == 2 and len(affinity) == 10,
        "context_groups_complete": set(context_summary["context_group"]) == {"MCRII_LINKED_ALL16", "NONLINKED_CONTROL30"},
    }
    check_table = pd.DataFrame([{"check": key, "passed": bool(value)} for key, value in checks.items()])
    check_table.to_csv(qa / "phase10k_expected_checks_v01.tsv", sep="\t", index=False)
    if not check_table["passed"].all():
        raise SystemExit("Phase 10K checks failed: " + ", ".join(check_table.loc[~check_table["passed"], "check"]))
    print("Phase 10K key findings:")
    for metric, value in key_rows:
        print(f"{metric}: {value}")
    print("\n[DONE] HypA recruitment-junction analysis completed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
