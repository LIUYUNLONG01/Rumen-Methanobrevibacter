#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO


TRUE_VALUES = {"true", "1", "yes", "y"}
MCRI_CLASS = "McrA_LIKE_BY_MCRI_LOCUS"
MCRII_CLASS = "PROVISIONAL_MrtA_LIKE_REFERENCE_CLADE"
MCRII_SPLIT = "PROVISIONAL_MCRII_LIKE_EXACT_UNROOTED_SPLIT"
MCRI_SPLIT = "OUTSIDE_EXACT_MCRII_REFERENCE_SPLIT"


def as_bool(value: object) -> bool:
    return str(value).strip().lower() in TRUE_VALUES


def parse_support(value: object) -> tuple[float | None, float | None]:
    text = "" if value is None else str(value).strip()
    if "/" not in text:
        try:
            return None, float(text)
        except ValueError:
            return None, None
    left, right = text.split("/", 1)
    try:
        sh = float(left)
    except ValueError:
        sh = None
    try:
        uf = float(right)
    except ValueError:
        uf = None
    return sh, uf


def edge_rows(tree):
    all_tips = {tip.name for tip in tree.get_terminals()}
    rows = []
    for index, clade in enumerate(tree.find_clades(order="preorder"), start=1):
        if clade is tree.root:
            continue
        side = {tip.name for tip in clade.get_terminals()}
        sh, uf = parse_support(clade.name)
        rows.append(
            {
                "edge_id": f"EDGE{index:04d}",
                "side": side,
                "complement": all_tips - side,
                "SH_aLRT": sh,
                "UFBoot": uf,
                "branch_length": clade.branch_length,
                "node_label": clade.name,
            }
        )
    return rows, all_tips


def exact_split(tree, group: set[str]):
    rows, _ = edge_rows(tree)
    for row in rows:
        if row["side"] == group or row["complement"] == group:
            return row
    return None


def tree_support(label: str, tree) -> dict:
    rows = []
    for clade in tree.find_clades(order="preorder"):
        if clade is tree.root or clade.is_terminal():
            continue
        sh, uf = parse_support(clade.name)
        rows.append({"SH": sh, "UF": uf, "branch": clade.branch_length})
    frame = pd.DataFrame(rows)
    return {
        "tree": label,
        "tips": len(tree.get_terminals()),
        "internal_branches": len(frame),
        "median_SH_aLRT": frame["SH"].median(),
        "median_UFBoot": frame["UF"].median(),
        "SH_aLRT_ge_80": int((frame["SH"] >= 80).sum()),
        "UFBoot_ge_95": int((frame["UF"] >= 95).sum()),
        "both_SH80_UF95": int(
            ((frame["SH"] >= 80) & (frame["UF"] >= 95)).sum()
        ),
        "near_zero_internal_branches_lt_0.0002": int(
            (frame["branch"] < 0.0002).sum()
        ),
    }


def alignment_dict(path: Path) -> dict[str, str]:
    records = {}
    with path.open("r", encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            records[record.id] = str(record.seq)
    return records


def p_distance(first: str, second: str) -> float:
    compared = 0
    differences = 0
    for a, b in zip(first, second):
        if a in "-?Xx" or b in "-?Xx":
            continue
        compared += 1
        differences += int(a != b)
    return differences / compared if compared else math.nan


def rankdata(values: np.ndarray) -> np.ndarray:
    return pd.Series(values).rank(method="average").to_numpy(dtype=float)


def spearman(values1: np.ndarray, values2: np.ndarray) -> float:
    if len(values1) < 3:
        return math.nan
    r1 = rankdata(values1)
    r2 = rankdata(values2)
    if np.std(r1) == 0 or np.std(r2) == 0:
        return math.nan
    return float(np.corrcoef(r1, r2)[0, 1])


def mantel_spearman(
    species_matrix: np.ndarray,
    gene_matrix: np.ndarray,
    permutations: int = 999,
    seed: int = 20260725,
) -> tuple[float, float, int]:
    n = species_matrix.shape[0]
    upper = np.triu_indices(n, k=1)
    species_vector = species_matrix[upper]
    gene_vector = gene_matrix[upper]
    valid = np.isfinite(species_vector) & np.isfinite(gene_vector)
    observed = spearman(species_vector[valid], gene_vector[valid])
    if not np.isfinite(observed):
        return observed, math.nan, int(valid.sum())
    rng = np.random.default_rng(seed)
    extreme = 0
    for _ in range(permutations):
        permutation = rng.permutation(n)
        permuted = gene_matrix[np.ix_(permutation, permutation)][upper]
        perm_valid = np.isfinite(species_vector) & np.isfinite(permuted)
        value = spearman(species_vector[perm_valid], permuted[perm_valid])
        if np.isfinite(value) and abs(value) >= abs(observed):
            extreme += 1
    p_value = (extreme + 1) / (permutations + 1)
    return observed, p_value, int(valid.sum())


def fitch_score(tree, tip_states: dict[str, int]) -> int:
    score = 0
    state_sets = {}
    for clade in tree.find_clades(order="postorder"):
        if clade.is_terminal():
            if clade.name not in tip_states:
                raise KeyError(f"No state for tree tip: {clade.name}")
            state_sets[id(clade)] = {int(tip_states[clade.name])}
            continue
        child_sets = [state_sets[id(child)] for child in clade.clades]
        current = set(child_sets[0])
        for child_set in child_sets[1:]:
            intersection = current & child_set
            if intersection:
                current = intersection
            else:
                current = current | child_set
                score += 1
        state_sets[id(clade)] = current
    return score


def haplotype_dispersion(
    table: pd.DataFrame,
    hap_col: str,
    cluster_col: str,
    species_col: str,
    species_tree,
    cluster_to_tip: dict[str, str],
) -> pd.DataFrame:
    rows = []
    for haplotype, group in table.groupby(hap_col):
        clusters = sorted(set(group[cluster_col]))
        tips = [cluster_to_tip[cluster] for cluster in clusters]
        distances = []
        for i, first in enumerate(tips):
            for second in tips[i + 1 :]:
                distances.append(species_tree.distance(first, second))
        split = exact_split(species_tree, set(tips)) if len(tips) > 1 else None
        rows.append(
            {
                "haplotype_id": haplotype,
                "records": len(group),
                "genomes": group["analysis_id"].nunique(),
                "ANI99_clusters": len(clusters),
                "GTDB_species_count": len({v for v in group[species_col] if v}),
                "GTDB_species": ";".join(sorted({v or "UNRESOLVED" for v in group[species_col]})),
                "clusters_form_exact_unrooted_species_tree_split": (
                    True if len(tips) == 1 else split is not None
                ),
                "species_tree_max_patristic_distance": max(distances) if distances else 0.0,
                "species_tree_mean_patristic_distance": (
                    sum(distances) / len(distances) if distances else 0.0
                ),
                "split_SH_aLRT": split["SH_aLRT"] if split else "",
                "split_UFBoot": split["UFBoot"] if split else "",
            }
        )
    return pd.DataFrame(rows).sort_values(
        ["ANI99_clusters", "species_tree_max_patristic_distance"],
        ascending=[False, False],
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    parser.add_argument("--permutations", type=int, default=999)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    root = analysis / "10_target_mcr_evolution"
    input_dir = root / "01_inputs"
    tree_dir = root / "02_gene_trees"
    result_dir = root / "03_audit"
    itol_dir = root / "04_itol"
    result_dir.mkdir(parents=True, exist_ok=True)
    itol_dir.mkdir(parents=True, exist_ok=True)

    cluster_path = input_dir / "Methanobrevibacter146_cluster_MCR_states_v01.tsv"
    mcra_path = input_dir / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv"
    abg_path = input_dir / "Methanobrevibacter_McrABG222_with_cluster_species_v01.tsv"
    mcra_hap_path = input_dir / "Methanobrevibacter_McrA69_haplotype_summary_v01.tsv"
    abg_hap_path = input_dir / "Methanobrevibacter_McrABG84_haplotype_summary_v01.tsv"
    mcra_alignment_path = input_dir / "Methanobrevibacter_McrA69_aligned_v01.faa"
    abg_alignment_path = input_dir / "Methanobrevibacter_McrABG84_aligned_v01.faa"
    rooted_species_path = input_dir / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    target_species_path = (
        analysis
        / "09_target_genus"
        / "03_species_tree"
        / "02_iqtree_v03_unique_contigs"
        / "Methanobrevibacter146_ar53"
        / "Methanobrevibacter146_ar53.treefile"
    )
    mcra_tree_path = tree_dir / "McrA69" / "Methanobrevibacter_McrA69.treefile"
    abg_tree_path = tree_dir / "McrABG84" / "Methanobrevibacter_McrABG84.treefile"

    required = [
        cluster_path,
        mcra_path,
        abg_path,
        mcra_hap_path,
        abg_hap_path,
        mcra_alignment_path,
        abg_alignment_path,
        rooted_species_path,
        target_species_path,
        mcra_tree_path,
        abg_tree_path,
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise SystemExit("Required Phase 7B inputs are missing:\n" + "\n".join(missing))

    clusters = pd.read_csv(cluster_path, sep="\t", dtype=str, keep_default_na=False)
    mcra = pd.read_csv(mcra_path, sep="\t", dtype=str, keep_default_na=False)
    abg = pd.read_csv(abg_path, sep="\t", dtype=str, keep_default_na=False)
    mcra_hap = pd.read_csv(mcra_hap_path, sep="\t", dtype=str, keep_default_na=False)
    abg_hap = pd.read_csv(abg_hap_path, sep="\t", dtype=str, keep_default_na=False)

    species_tree = Phylo.read(target_species_path, "newick")
    rooted_species_tree = Phylo.read(rooted_species_path, "newick")
    mcra_tree = Phylo.read(mcra_tree_path, "newick")
    abg_tree = Phylo.read(abg_tree_path, "newick")

    tree_summaries = pd.DataFrame(
        [
            tree_support("Methanobrevibacter146_ar53", species_tree),
            tree_support("Methanobrevibacter_McrA69", mcra_tree),
            tree_support("Methanobrevibacter_McrABG84", abg_tree),
        ]
    )
    tree_summaries.to_csv(
        result_dir / "target_species_and_gene_tree_support_v01.tsv",
        sep="\t",
        index=False,
    )

    # Exact MCRI/MCRII separation in target gene trees.
    mcra_class = mcra_hap.set_index("haplotype_id")["paralog_class"].to_dict()
    abg_class = abg_hap.set_index("mcrABG_haplotype_id")["lineage_class"].to_dict()
    lineage_rows = []
    for label, tree, classes, target_class in (
        ("McrA69", mcra_tree, mcra_class, "MCRII_MrtA_LIKE"),
        ("McrABG84", abg_tree, abg_class, "MCRII_MrtA_LIKE"),
    ):
        tips = {tip.name for tip in tree.get_terminals()}
        group = {tip for tip in tips if classes.get(tip) == target_class}
        match = exact_split(tree, group) if len(group) > 1 else None
        lineage_rows.append(
            {
                "tree": label,
                "MCRII_tip_count": len(group),
                "MCRI_or_other_tip_count": len(tips - group),
                "MCRII_exact_unrooted_split": match is not None,
                "SH_aLRT": match["SH_aLRT"] if match else "",
                "UFBoot": match["UFBoot"] if match else "",
                "branch_length": match["branch_length"] if match else "",
            }
        )
    lineage_audit = pd.DataFrame(lineage_rows)
    lineage_audit.to_csv(
        result_dir / "target_MCRI_MCRII_lineage_separation_v01.tsv",
        sep="\t",
        index=False,
    )

    cluster_to_tip = clusters.set_index("cluster_id")["species_tree_tip"].to_dict()
    mcra_dispersion = haplotype_dispersion(
        mcra,
        "haplotype_id",
        "cluster_id",
        "assigned_species",
        species_tree,
        cluster_to_tip,
    )
    abg_dispersion = haplotype_dispersion(
        abg,
        "mcrABG_haplotype_id",
        "cluster_id",
        "assigned_species",
        species_tree,
        cluster_to_tip,
    )
    mcra_dispersion.to_csv(
        result_dir / "McrA69_haplotype_species_tree_dispersion_v01.tsv",
        sep="\t",
        index=False,
    )
    abg_dispersion.to_csv(
        result_dir / "McrABG84_haplotype_species_tree_dispersion_v01.tsv",
        sep="\t",
        index=False,
    )

    # Pairwise distance concordance for primary MCRI-like haplotypes.
    mcra_sequences = alignment_dict(mcra_alignment_path)
    abg_sequences = alignment_dict(abg_alignment_path)
    concordance_rows = []
    for label, hap_column, sequences in (
        ("primary_MCRI_McrA", "primary_MCRI_McrA_haplotype", mcra_sequences),
        ("primary_MCRI_McrABG", "primary_MCRI_McrABG_haplotype", abg_sequences),
    ):
        subset = clusters[clusters[hap_column].ne("")].copy()
        subset = subset[subset[hap_column].isin(sequences)].copy()
        cluster_ids = subset["cluster_id"].tolist()
        tips = subset["species_tree_tip"].tolist()
        haplotypes = subset[hap_column].tolist()
        n = len(subset)
        species_matrix = np.zeros((n, n), dtype=float)
        gene_matrix = np.zeros((n, n), dtype=float)
        for i in range(n):
            for j in range(i + 1, n):
                species_distance = species_tree.distance(tips[i], tips[j])
                gene_distance = p_distance(sequences[haplotypes[i]], sequences[haplotypes[j]])
                species_matrix[i, j] = species_matrix[j, i] = species_distance
                gene_matrix[i, j] = gene_matrix[j, i] = gene_distance
        rho, p_value, pair_count = mantel_spearman(
            species_matrix,
            gene_matrix,
            permutations=args.permutations,
        )
        concordance_rows.append(
            {
                "comparison": label,
                "ANI99_clusters": n,
                "pairwise_distances": pair_count,
                "Spearman_rho_species_vs_gene_distance": rho,
                "permutation_P_two_sided": p_value,
                "permutations": args.permutations,
            }
        )
    concordance = pd.DataFrame(concordance_rows)
    concordance.to_csv(
        result_dir / "MCR_species_tree_distance_concordance_v01.tsv",
        sep="\t",
        index=False,
    )

    # Minimum state changes on the family-stem-rooted target species tree.
    traits = {
        "MCRI_like_McrA": clusters.set_index("species_tree_tip")["has_MCRI_like_McrA"].map(as_bool).astype(int).to_dict(),
        "MCRII_MrtA_like_McrA": clusters.set_index("species_tree_tip")["has_MCRII_MrtA_like_McrA"].map(as_bool).astype(int).to_dict(),
        "strict_McrABG": clusters.set_index("species_tree_tip")["has_strict_McrABG_locus"].map(as_bool).astype(int).to_dict(),
        "mcrDG_fusion": clusters.set_index("species_tree_tip")["has_mcrDG_fusion"].map(as_bool).astype(int).to_dict(),
        "no_MCR_signal": clusters.set_index("species_tree_tip")["MCR_state_v01"].eq("NO_MCR_SIGNAL").astype(int).to_dict(),
    }
    parsimony_rows = []
    for trait, states in traits.items():
        parsimony_rows.append(
            {
                "trait": trait,
                "positive_tips": sum(states.values()),
                "negative_tips": len(states) - sum(states.values()),
                "Fitch_minimum_changes": fitch_score(rooted_species_tree, states),
            }
        )
    parsimony = pd.DataFrame(parsimony_rows)
    parsimony.to_csv(
        result_dir / "MCR_trait_Fitch_parsimony_v01.tsv",
        sep="\t",
        index=False,
    )

    # Gene-tree iTOL annotations.
    with (itol_dir / "itol_McrA69_paralog_class_v01.txt").open("w", encoding="utf-8") as handle:
        colors = {
            "MCRI_LIKE": "#2166AC",
            "MCRII_MrtA_LIKE": "#C51B7D",
            "MIXED_OR_UNRESOLVED": "#FDAE61",
        }
        handle.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tMcrA paralog class\nCOLOR\t#000000\nDATA\n")
        for haplotype, klass in sorted(mcra_class.items()):
            handle.write(f"{haplotype}\t{colors.get(klass, '#BDBDBD')}\t{klass}\n")

    with (itol_dir / "itol_McrABG84_lineage_class_v01.txt").open("w", encoding="utf-8") as handle:
        colors = {
            "MCRI_LIKE": "#2166AC",
            "MCRII_MrtA_LIKE": "#C51B7D",
            "MIXED_OR_UNRESOLVED": "#FDAE61",
        }
        handle.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tMcrABG lineage\nCOLOR\t#000000\nDATA\n")
        for haplotype, klass in sorted(abg_class.items()):
            handle.write(f"{haplotype}\t{colors.get(klass, '#BDBDBD')}\t{klass}\n")

    summary_metrics = [
        ("species_tree_tips", len(species_tree.get_terminals())),
        ("McrA_gene_tree_tips", len(mcra_tree.get_terminals())),
        ("McrABG_gene_tree_tips", len(abg_tree.get_terminals())),
        ("McrA_haplotypes_in_multiple_ANI99_clusters", int((mcra_dispersion["ANI99_clusters"] > 1).sum())),
        ("McrA_multicluster_haplotypes_nonmonophyletic_on_species_tree", int(((mcra_dispersion["ANI99_clusters"] > 1) & ~mcra_dispersion["clusters_form_exact_unrooted_species_tree_split"].map(as_bool)).sum())),
        ("McrABG_haplotypes_in_multiple_ANI99_clusters", int((abg_dispersion["ANI99_clusters"] > 1).sum())),
        ("McrABG_multicluster_haplotypes_nonmonophyletic_on_species_tree", int(((abg_dispersion["ANI99_clusters"] > 1) & ~abg_dispersion["clusters_form_exact_unrooted_species_tree_split"].map(as_bool)).sum())),
        ("MCRII_positive_ANI99_clusters", int(clusters["has_MCRII_MrtA_like_McrA"].map(as_bool).sum())),
        ("mcrDG_fusion_positive_ANI99_clusters", int(clusters["has_mcrDG_fusion"].map(as_bool).sum())),
    ]
    with (result_dir / "phase7b_target_MCR_evolution_QA_summary_v01.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(summary_metrics)

    for key, value in summary_metrics:
        print(f"{key}: {value}")
    print("\nTree support:")
    print(tree_summaries.to_string(index=False))
    print("\nMCRI/MCRII lineage separation:")
    print(lineage_audit.to_string(index=False))
    print("\nDistance concordance:")
    print(concordance.to_string(index=False))
    print("\nTrait parsimony:")
    print(parsimony.to_string(index=False))
    print("\n[DONE] Target MCR evolution analyses completed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
