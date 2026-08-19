#!/usr/bin/env python3
from __future__ import annotations

import argparse
import copy
import csv
import re
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Phylo.BaseTree import Tree
from Bio.SeqRecord import SeqRecord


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


def read_alignment(path: Path) -> dict[str, SeqRecord]:
    records = {}
    with path.open("r", encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            if record.id in records:
                raise ValueError(f"Duplicate alignment ID: {record.id}")
            records[record.id] = record
    return records


def write_subset_alignment(
    source_path: Path,
    ids: set[str],
    output_path: Path,
) -> tuple[int, int]:
    source = read_alignment(source_path)
    missing = sorted(ids - set(source))
    if missing:
        raise SystemExit(
            f"{len(missing)} target IDs missing from alignment {source_path}: "
            f"{missing[:20]}"
        )
    records = []
    lengths = set()
    for identifier in sorted(ids):
        source_record = source[identifier]
        record = SeqRecord(
            seq=source_record.seq,
            id=identifier,
            name=identifier,
            description="",
        )
        records.append(record)
        lengths.add(len(record.seq))
    if len(lengths) != 1:
        raise SystemExit(
            f"Target alignment has multiple lengths: {sorted(lengths)}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(records, handle, "fasta")
    return len(records), next(iter(lengths))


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
                "clade": clade,
                "side": side,
                "complement": all_tips - side,
                "SH_aLRT": sh,
                "UFBoot": uf,
                "branch_length": clade.branch_length,
                "node_label": clade.name,
            }
        )
    return rows, all_tips


def exact_group_split(tree, group: set[str]):
    rows, _ = edge_rows(tree)
    for row in rows:
        if row["side"] == group:
            return row, "DESCENDANT"
        if row["complement"] == group:
            return row, "COMPLEMENT"
    return None, ""


def best_group_split(tree, group: set[str]):
    rows, all_tips = edge_rows(tree)
    other = all_tips - group
    best = None
    for row in rows:
        for orientation, side in (
            ("DESCENDANT", row["side"]),
            ("COMPLEMENT", row["complement"]),
        ):
            tp = len(side & group)
            fp = len(side - group)
            fn = len(group - side)
            tn = len(other - side)
            sensitivity = tp / len(group) if group else 0.0
            specificity = tn / len(other) if other else 0.0
            balanced = (sensitivity + specificity) / 2.0
            candidate = {
                **row,
                "orientation": orientation,
                "tip_count": len(side),
                "true_positive": tp,
                "false_positive": fp,
                "false_negative": fn,
                "true_negative": tn,
                "balanced_accuracy": balanced,
                "selected_side": side,
            }
            key = (
                balanced,
                -(fp + fn),
                -abs(len(side) - len(group)),
                row["UFBoot"] if row["UFBoot"] is not None else -1,
            )
            if best is None or key > best[0]:
                best = (key, candidate)
    return best[1]


def support_summary(label: str, tree_path: Path) -> dict:
    tree = Phylo.read(tree_path, "newick")
    support_rows = []
    for clade in tree.find_clades(order="preorder"):
        if clade is tree.root or clade.is_terminal():
            continue
        sh, uf = parse_support(clade.name)
        support_rows.append(
            {
                "SH": sh,
                "UF": uf,
                "branch": clade.branch_length,
            }
        )
    frame = pd.DataFrame(support_rows)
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


def build_rooted_target_subtree(
    family_tree_path: Path,
    target_ids: set[str],
    output_path: Path,
) -> dict:
    original = Phylo.read(family_tree_path, "newick")
    original_tips = {tip.name for tip in original.get_terminals()}
    if not target_ids <= original_tips:
        missing = sorted(target_ids - original_tips)
        raise SystemExit(
            f"Target tips missing from family tree: {missing[:20]}"
        )
    match, orientation = exact_group_split(original, target_ids)
    if match is None:
        raise SystemExit(
            "Methanobrevibacter is not separated by an exact edge in the "
            "Methanobacteriaceae tree"
        )
    non_target = sorted(original_tips - target_ids)
    if not non_target:
        raise SystemExit("No family-tree outgroup tips are available")
    working = copy.deepcopy(original)
    working.root_with_outgroup(non_target[0])
    target_mrca = working.common_ancestor(sorted(target_ids))
    observed = {tip.name for tip in target_mrca.get_terminals()}
    if observed != target_ids:
        raise SystemExit(
            "Target clade could not be recovered after outgroup rooting: "
            f"observed={len(observed)}, expected={len(target_ids)}"
        )
    rooted = Tree(root=copy.deepcopy(target_mrca), rooted=True)
    rooted.root.branch_length = 0.0
    output_path.parent.mkdir(parents=True, exist_ok=True)
    Phylo.write(rooted, output_path, "newick")
    return {
        "target_tips": len(target_ids),
        "family_tips": len(original_tips),
        "stem_orientation_in_original_tree": orientation,
        "stem_SH_aLRT": match["SH_aLRT"],
        "stem_UFBoot": match["UFBoot"],
        "stem_branch_length": match["branch_length"],
        "rooting_outgroup_tip": non_target[0],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--analysis-dir", required=True)
    args = parser.parse_args()

    analysis = Path(args.analysis_dir).expanduser().resolve()
    target_root = analysis / "09_target_genus"
    table_dir = target_root / "01_curated_tables"
    species_tree_root = target_root / "03_species_tree"
    out = analysis / "10_target_mcr_evolution"
    input_dir = out / "01_inputs"
    audit_dir = out / "03_audit"
    itol_dir = out / "04_itol"
    for path in (input_dir, audit_dir, itol_dir):
        path.mkdir(parents=True, exist_ok=True)

    all447_path = table_dir / "Methanobrevibacter_all447_genomes_v01.tsv"
    reps146_path = (
        table_dir / "Methanobrevibacter_ANI99_AF50_146_representatives_v01.tsv"
    )
    clusters_path = table_dir / "Methanobrevibacter_146_cluster_MCR_summary_v01.tsv"
    mcra_path = table_dir / "Methanobrevibacter_McrA_proteins_v01.tsv"
    abg_path = table_dir / "Methanobrevibacter_McrABG_loci_v01.tsv"
    mcra_alignment_source = (
        analysis
        / "06_mcra_phylogeny"
        / "02_tree"
        / "mcrA_exact_haplotypes.mafft.clipkit.faa"
    )
    abg_alignment_source = (
        analysis
        / "06_mcrabg_phylogeny"
        / "02_tree"
        / "McrABG_locus_haplotypes.concat.faa"
    )
    abg_partitions_source = (
        analysis
        / "06_mcrabg_phylogeny"
        / "02_tree"
        / "McrABG_locus_haplotypes.partitions.nex"
    )
    all398_tree_path = (
        species_tree_root
        / "02_iqtree_v03_unique_contigs"
        / "all398_ar53"
        / "all398_ar53.treefile"
    )
    family_tree_path = (
        species_tree_root
        / "02_iqtree_v03_unique_contigs"
        / "Methanobacteriaceae_ar53"
        / "Methanobacteriaceae_ar53.treefile"
    )
    target_tree_path = (
        species_tree_root
        / "02_iqtree_v03_unique_contigs"
        / "Methanobrevibacter146_ar53"
        / "Methanobrevibacter146_ar53.treefile"
    )

    required = [
        all447_path,
        reps146_path,
        clusters_path,
        mcra_path,
        abg_path,
        mcra_alignment_source,
        abg_alignment_source,
        abg_partitions_source,
        all398_tree_path,
        family_tree_path,
        target_tree_path,
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise SystemExit("Required inputs are missing:\n" + "\n".join(missing))

    all447 = pd.read_csv(
        all447_path, sep="\t", dtype=str, keep_default_na=False
    )
    reps146 = pd.read_csv(
        reps146_path, sep="\t", dtype=str, keep_default_na=False
    )
    clusters = pd.read_csv(
        clusters_path, sep="\t", dtype=str, keep_default_na=False
    )
    mcra = pd.read_csv(
        mcra_path, sep="\t", dtype=str, keep_default_na=False
    )
    abg = pd.read_csv(
        abg_path, sep="\t", dtype=str, keep_default_na=False
    )

    expected = {
        "target_genomes": 447,
        "target_clusters": 146,
        "McrA_proteins": 242,
        "McrA_haplotypes": 69,
        "McrABG_loci": 222,
        "McrABG_haplotypes": 84,
    }
    observed = {
        "target_genomes": len(all447),
        "target_clusters": len(reps146),
        "McrA_proteins": len(mcra),
        "McrA_haplotypes": mcra["haplotype_id"].nunique(),
        "McrABG_loci": len(abg),
        "McrABG_haplotypes": abg["mcrABG_haplotype_id"].nunique(),
    }
    for key, value in expected.items():
        if observed[key] != value:
            raise SystemExit(
                f"Unexpected {key}: expected={value}, observed={observed[key]}"
            )

    genome_metadata = all447[
        [
            "analysis_id",
            "cluster_id",
            "assigned_species",
            "checkm2_quality_tier",
            "checkm2_completeness",
            "checkm2_contamination",
            "data_source",
            "source_group",
        ]
    ].drop_duplicates("analysis_id")

    mcra = mcra.merge(
        genome_metadata,
        on="analysis_id",
        how="left",
        validate="many_to_one",
        suffixes=("", "_genome"),
    )
    abg = abg.merge(
        genome_metadata,
        on="analysis_id",
        how="left",
        validate="many_to_one",
        suffixes=("", "_genome"),
    )
    if mcra["cluster_id"].eq("").any() or abg["cluster_id"].eq("").any():
        raise SystemExit("Some target MCR records failed to map to ANI clusters")

    target_mcra_ids = set(mcra["haplotype_id"])
    target_abg_ids = set(abg["mcrABG_haplotype_id"])

    mcra_alignment = input_dir / "Methanobrevibacter_McrA69_aligned_v01.faa"
    abg_alignment = input_dir / "Methanobrevibacter_McrABG84_aligned_v01.faa"
    mcra_count, mcra_length = write_subset_alignment(
        mcra_alignment_source, target_mcra_ids, mcra_alignment
    )
    abg_count, abg_length = write_subset_alignment(
        abg_alignment_source, target_abg_ids, abg_alignment
    )
    partitions_out = input_dir / "Methanobrevibacter_McrABG84_partitions_v01.nex"
    partitions_out.write_text(
        abg_partitions_source.read_text(encoding="utf-8"), encoding="utf-8"
    )

    mcra["is_MCRI_like"] = mcra["provisional_paralog_class"].eq(MCRI_CLASS)
    mcra["is_MCRII_like"] = mcra["provisional_paralog_class"].eq(MCRII_CLASS)
    mcra["is_unresolved"] = ~(
        mcra["is_MCRI_like"] | mcra["is_MCRII_like"]
    )
    abg["is_MCRI_like"] = abg["selected_split_class"].eq(MCRI_SPLIT)
    abg["is_MCRII_like"] = abg["selected_split_class"].eq(MCRII_SPLIT)
    abg["has_fusion_bool"] = abg["has_mcrDG_fusion"].map(as_bool)

    def joined(values):
        return ";".join(sorted({str(value) for value in values if str(value)}))

    mcra_hap = (
        mcra.groupby("haplotype_id")
        .agg(
            proteins=("protein_id", "size"),
            genomes=("analysis_id", "nunique"),
            ANI99_clusters=("cluster_id", "nunique"),
            GTDB_species=("assigned_species", joined),
            GTDB_species_count=("assigned_species", lambda x: len({v for v in x if v})),
            MCRI_like_proteins=("is_MCRI_like", "sum"),
            MCRII_like_proteins=("is_MCRII_like", "sum"),
            unresolved_proteins=("is_unresolved", "sum"),
            locus_types=("locus_type", joined),
            data_sources=("data_source", joined),
        )
        .reset_index()
    )
    mcra_hap["paralog_class"] = mcra_hap.apply(
        lambda row: (
            "MCRI_LIKE"
            if int(row["MCRI_like_proteins"]) > 0
            and int(row["MCRII_like_proteins"]) == 0
            else (
                "MCRII_MrtA_LIKE"
                if int(row["MCRII_like_proteins"]) > 0
                and int(row["MCRI_like_proteins"]) == 0
                else "MIXED_OR_UNRESOLVED"
            )
        ),
        axis=1,
    )
    mcra_hap.to_csv(
        input_dir / "Methanobrevibacter_McrA69_haplotype_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    abg_hap = (
        abg.groupby("mcrABG_haplotype_id")
        .agg(
            loci=("locus_id", "size"),
            genomes=("analysis_id", "nunique"),
            ANI99_clusters=("cluster_id", "nunique"),
            GTDB_species=("assigned_species", joined),
            GTDB_species_count=("assigned_species", lambda x: len({v for v in x if v})),
            MCRI_like_loci=("is_MCRI_like", "sum"),
            MCRII_like_loci=("is_MCRII_like", "sum"),
            fusion_loci=("has_fusion_bool", "sum"),
            locus_types=("locus_type", joined),
            data_sources=("data_source", joined),
        )
        .reset_index()
    )
    abg_hap["lineage_class"] = abg_hap.apply(
        lambda row: (
            "MCRI_LIKE"
            if int(row["MCRI_like_loci"]) > 0
            and int(row["MCRII_like_loci"]) == 0
            else (
                "MCRII_MrtA_LIKE"
                if int(row["MCRII_like_loci"]) > 0
                and int(row["MCRI_like_loci"]) == 0
                else "MIXED_OR_UNRESOLVED"
            )
        ),
        axis=1,
    )
    abg_hap.to_csv(
        input_dir / "Methanobrevibacter_McrABG84_haplotype_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Cluster-level states and primary haplotypes.
    cluster_rows = []
    reps_by_cluster = reps146.set_index("cluster_id")
    for cluster_id, cluster_record in clusters.groupby("cluster_id", sort=True):
        base = cluster_record.iloc[0].to_dict()
        mcra_group = mcra[mcra["cluster_id"].eq(cluster_id)]
        abg_group = abg[abg["cluster_id"].eq(cluster_id)]

        def primary_haplotype(frame, id_col, mask):
            subset = frame[mask]
            if subset.empty:
                return ""
            counts = subset[id_col].value_counts()
            maximum = counts.max()
            return sorted(counts[counts.eq(maximum)].index)[0]

        primary_mcri_mcra = primary_haplotype(
            mcra, "haplotype_id", mcra["cluster_id"].eq(cluster_id) & mcra["is_MCRI_like"]
        )
        primary_mcrii_mcra = primary_haplotype(
            mcra, "haplotype_id", mcra["cluster_id"].eq(cluster_id) & mcra["is_MCRII_like"]
        )
        primary_mcri_abg = primary_haplotype(
            abg, "mcrABG_haplotype_id", abg["cluster_id"].eq(cluster_id) & abg["is_MCRI_like"]
        )
        primary_mcrii_abg = primary_haplotype(
            abg, "mcrABG_haplotype_id", abg["cluster_id"].eq(cluster_id) & abg["is_MCRII_like"]
        )

        has_mcri = bool(mcra_group["is_MCRI_like"].any())
        has_mcrii = bool(mcra_group["is_MCRII_like"].any())
        has_unresolved = bool(mcra_group["is_unresolved"].any())
        has_abg = not abg_group.empty
        has_fusion = bool(abg_group["has_fusion_bool"].any())

        if has_mcri and has_mcrii:
            state = "MCRI_AND_MCRII_DUAL"
        elif has_mcrii:
            state = "MCRII_ONLY"
        elif has_mcri:
            state = "MCRI_ONLY"
        elif has_unresolved:
            state = "MCRA_FRAGMENTED_OR_UNRESOLVED"
        elif str(base["MCR_context_role"]) == "OTHER_MCR_SUBUNITS_CONTEXT":
            state = "OTHER_MCR_SUBUNITS_ONLY"
        else:
            state = "NO_MCR_SIGNAL"

        rep = reps_by_cluster.loc[cluster_id]
        cluster_rows.append(
            {
                **base,
                "species_tree_tip": rep["final_representative_analysis_id"],
                "GTDB_species": rep["species"],
                "MCR_state_v01": state,
                "has_MCRI_like_McrA": has_mcri,
                "has_MCRII_MrtA_like_McrA": has_mcrii,
                "has_unresolved_McrA": has_unresolved,
                "has_strict_McrABG_locus": has_abg,
                "has_mcrDG_fusion": has_fusion,
                "McrA_proteins": len(mcra_group),
                "McrA_haplotypes": mcra_group["haplotype_id"].nunique(),
                "McrABG_loci": len(abg_group),
                "McrABG_haplotypes": abg_group["mcrABG_haplotype_id"].nunique(),
                "primary_MCRI_McrA_haplotype": primary_mcri_mcra,
                "primary_MCRII_McrA_haplotype": primary_mcrii_mcra,
                "primary_MCRI_McrABG_haplotype": primary_mcri_abg,
                "primary_MCRII_McrABG_haplotype": primary_mcrii_abg,
            }
        )

    cluster_states = pd.DataFrame(cluster_rows)
    cluster_states.to_csv(
        input_dir / "Methanobrevibacter146_cluster_MCR_states_v01.tsv",
        sep="\t",
        index=False,
    )
    mcra.to_csv(
        input_dir / "Methanobrevibacter_McrA242_with_cluster_species_v01.tsv",
        sep="\t",
        index=False,
    )
    abg.to_csv(
        input_dir / "Methanobrevibacter_McrABG222_with_cluster_species_v01.tsv",
        sep="\t",
        index=False,
    )

    target_ids = set(reps146["final_representative_analysis_id"])
    rooted_tree_path = input_dir / "Methanobrevibacter146_rooted_from_family_stem_v01.treefile"
    stem = build_rooted_target_subtree(
        family_tree_path=family_tree_path,
        target_ids=target_ids,
        output_path=rooted_tree_path,
    )
    pd.DataFrame([stem]).to_csv(
        audit_dir / "Methanobrevibacter_stem_rooting_QA_v01.tsv",
        sep="\t",
        index=False,
    )

    support = pd.DataFrame(
        [
            support_summary("all398_ar53", all398_tree_path),
            support_summary("Methanobacteriaceae_ar53", family_tree_path),
            support_summary("Methanobrevibacter146_ar53", target_tree_path),
        ]
    )
    support.to_csv(
        audit_dir / "species_tree_support_summary_v01.tsv",
        sep="\t",
        index=False,
    )

    # Root-independent species-label exclusivity audit.
    target_tree = Phylo.read(target_tree_path, "newick")
    tip_species = reps146.set_index("final_representative_analysis_id")["species"].to_dict()
    audit_rows = []
    for species, group in reps146.groupby("species", dropna=False):
        if not species:
            continue
        tips = set(group["final_representative_analysis_id"])
        if len(tips) == 1:
            audit_rows.append(
                {
                    "GTDB_species": species,
                    "tip_count": 1,
                    "unrooted_exclusive_clade": True,
                    "status": "SINGLETON",
                    "SH_aLRT": "",
                    "UFBoot": "",
                    "extra_tips": "",
                    "missing_tips": "",
                    "extra_tip_species": "",
                }
            )
            continue
        match, orientation = exact_group_split(target_tree, tips)
        if match is not None:
            audit_rows.append(
                {
                    "GTDB_species": species,
                    "tip_count": len(tips),
                    "unrooted_exclusive_clade": True,
                    "status": "EXACT_UNROOTED_SPLIT",
                    "SH_aLRT": match["SH_aLRT"],
                    "UFBoot": match["UFBoot"],
                    "extra_tips": "",
                    "missing_tips": "",
                    "extra_tip_species": "",
                }
            )
        else:
            best = best_group_split(target_tree, tips)
            extra = sorted(best["selected_side"] - tips)
            missing = sorted(tips - best["selected_side"])
            audit_rows.append(
                {
                    "GTDB_species": species,
                    "tip_count": len(tips),
                    "unrooted_exclusive_clade": False,
                    "status": "BEST_NONEXCLUSIVE_SPLIT",
                    "SH_aLRT": best["SH_aLRT"],
                    "UFBoot": best["UFBoot"],
                    "extra_tips": ";".join(extra),
                    "missing_tips": ";".join(missing),
                    "extra_tip_species": ";".join(
                        sorted({tip_species.get(tip, "") or "UNRESOLVED" for tip in extra})
                    ),
                }
            )
    species_audit = pd.DataFrame(audit_rows).sort_values(
        ["tip_count", "GTDB_species"], ascending=[False, True]
    )
    species_audit.to_csv(
        audit_dir / "GTDB_species_unrooted_clade_audit_v01.tsv",
        sep="\t",
        index=False,
    )

    # iTOL annotation files.
    state_colors = {
        "MCRI_AND_MCRII_DUAL": "#7B3294",
        "MCRII_ONLY": "#C51B7D",
        "MCRI_ONLY": "#2166AC",
        "MCRA_FRAGMENTED_OR_UNRESOLVED": "#FDAE61",
        "OTHER_MCR_SUBUNITS_ONLY": "#BDBDBD",
        "NO_MCR_SIGNAL": "#F0F0F0",
    }
    with (itol_dir / "itol_Methanobrevibacter_MCR_state_v01.txt").open(
        "w", encoding="utf-8"
    ) as handle:
        handle.write("DATASET_COLORSTRIP\nSEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tMCR state\nCOLOR\t#000000\n")
        handle.write("LEGEND_TITLE\tMCR state\n")
        handle.write("LEGEND_SHAPES\t" + "\t".join("1" for _ in state_colors) + "\n")
        handle.write("LEGEND_COLORS\t" + "\t".join(state_colors.values()) + "\n")
        handle.write("LEGEND_LABELS\t" + "\t".join(state_colors.keys()) + "\n")
        handle.write("DATA\n")
        for _, row in cluster_states.iterrows():
            state = row["MCR_state_v01"]
            handle.write(
                f"{row['species_tree_tip']}\t{state_colors[state]}\t{state}\n"
            )

    with (itol_dir / "itol_Methanobrevibacter_MCR_features_v01.txt").open(
        "w", encoding="utf-8"
    ) as handle:
        handle.write("DATASET_BINARY\nSEPARATOR TAB\n")
        handle.write("DATASET_LABEL\tMCR features\nCOLOR\t#000000\n")
        handle.write("FIELD_SHAPES\t1\t1\t2\t3\n")
        handle.write("FIELD_LABELS\tMCRI-like\tMCRII/MrtA-like\tMcrDG fusion\tNo MCR signal\n")
        handle.write("FIELD_COLORS\t#2166AC\t#C51B7D\t#762A83\t#BDBDBD\n")
        handle.write("DATA\n")
        for _, row in cluster_states.iterrows():
            values = [
                int(as_bool(row["has_MCRI_like_McrA"])),
                int(as_bool(row["has_MCRII_MrtA_like_McrA"])),
                int(as_bool(row["has_mcrDG_fusion"])),
                int(row["MCR_state_v01"] == "NO_MCR_SIGNAL"),
            ]
            handle.write(
                f"{row['species_tree_tip']}\t" + "\t".join(map(str, values)) + "\n"
            )

    qa_metrics = [
        ("target_genomes", len(all447)),
        ("target_ANI99_clusters", len(reps146)),
        ("target_McrA_proteins", len(mcra)),
        ("target_McrA_haplotypes", mcra_count),
        ("target_McrA_alignment_length_aa", mcra_length),
        ("target_McrABG_loci", len(abg)),
        ("target_McrABG_haplotypes", abg_count),
        ("target_McrABG_alignment_length_aa", abg_length),
        ("clusters_MCRI_only", int(cluster_states["MCR_state_v01"].eq("MCRI_ONLY").sum())),
        ("clusters_MCRII_only", int(cluster_states["MCR_state_v01"].eq("MCRII_ONLY").sum())),
        ("clusters_dual_MCRI_MCRII", int(cluster_states["MCR_state_v01"].eq("MCRI_AND_MCRII_DUAL").sum())),
        ("clusters_with_mcrDG_fusion", int(cluster_states["has_mcrDG_fusion"].map(as_bool).sum())),
        ("clusters_no_MCR_signal", int(cluster_states["MCR_state_v01"].eq("NO_MCR_SIGNAL").sum())),
        ("Methanobrevibacter_stem_SH_aLRT", stem["stem_SH_aLRT"]),
        ("Methanobrevibacter_stem_UFBoot", stem["stem_UFBoot"]),
        ("multi_tip_GTDB_species_labels", int((species_audit["tip_count"] > 1).sum())),
        ("multi_tip_species_exact_unrooted_clades", int(((species_audit["tip_count"] > 1) & species_audit["unrooted_exclusive_clade"].map(as_bool)).sum())),
    ]
    with (audit_dir / "phase7b_input_QA_summary_v01.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(qa_metrics)

    for key, value in qa_metrics:
        print(f"{key}: {value}")
    print("\nSpecies-tree support summary:")
    print(support.to_string(index=False))
    print("\n[DONE] Target MCR evolution inputs and species-tree audits are ready.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
