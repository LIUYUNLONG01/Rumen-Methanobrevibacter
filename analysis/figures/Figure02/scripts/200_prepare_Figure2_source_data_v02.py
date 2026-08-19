#!/usr/bin/env python3
"""Rebuild Figure 2 v02 source tables from the frozen phase 10 inputs.

Usage:
    python scripts/200_prepare_Figure2_source_data_v02.py [PACKAGE_DIR]

The script expects two archives under PACKAGE_DIR/inputs:
- Mb_MCR_Figure2_pangenome_inputs_20260730T143735Z.tar.gz
- Mb_MCR_phase10f_candidate_annotation_20260729T064342Z.tar.gz
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

PACKAGE_DIR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd().resolve()
INPUT_DIR = PACKAGE_DIR / "inputs"
SOURCE_DIR = PACKAGE_DIR / "source_data"
QA_DIR = PACKAGE_DIR / "QA"
PROV_DIR = PACKAGE_DIR / "provenance"
for d in (SOURCE_DIR, QA_DIR, PROV_DIR):
    d.mkdir(parents=True, exist_ok=True)

PANGENOME_ARCHIVE = INPUT_DIR / "Mb_MCR_Figure2_pangenome_inputs_20260730T143735Z.tar.gz"
ANNOTATION_ARCHIVE = INPUT_DIR / "Mb_MCR_phase10f_candidate_annotation_20260729T064342Z.tar.gz"
for path in (PANGENOME_ARCHIVE, ANNOTATION_ARCHIVE):
    if not path.exists():
        raise FileNotFoundError(f"Missing required input archive: {path}")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path: Path, **kwargs) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", low_memory=False, **kwargs)


with tempfile.TemporaryDirectory(prefix="mb_mcr_fig2_v02_") as tmp:
    tmp = Path(tmp)
    with tarfile.open(PANGENOME_ARCHIVE, "r:gz") as tf:
        tf.extractall(tmp / "pangenome")
    with tarfile.open(ANNOTATION_ARCHIVE, "r:gz") as tf:
        tf.extractall(tmp / "annotation")

    p_root_candidates = list((tmp / "pangenome").glob("Mb_MCR_Figure2_pangenome_inputs_*"))
    if len(p_root_candidates) != 1:
        raise RuntimeError(f"Expected one pangenome root, found {len(p_root_candidates)}")
    p_root = p_root_candidates[0]
    a_root = tmp / "annotation" / "20_rumen_pangenome" / "08_candidate_functional_annotation"

    # Panel a: cluster-balanced pangenome accumulation and Heaps' summaries.
    openness = p_root / "20_rumen_pangenome" / "05_quality_aware_pangenome" / "03_openness"
    a_curve = read_tsv(openness / "pangenome_accumulation_curve_summary_v01.tsv")
    a_curve = a_curve[
        a_curve["cohort_id"].isin(["R146_ALL_MEMBER_CLUSTER", "R85_HQMQ_CLUSTER"])
        & (a_curve["universe"] == "assigned_non_short_dominated")
    ].copy()
    cohort_labels = {
        "R146_ALL_MEMBER_CLUSTER": "All 146 ANI clusters",
        "R85_HQMQ_CLUSTER": "85 HQ/MQ-supported ANI clusters",
    }
    a_curve["cohort_label"] = a_curve["cohort_id"].map(cohort_labels)
    a_curve.to_csv(SOURCE_DIR / "Figure2a_open_pangenome_curve_v02.tsv", sep="\t", index=False)

    a_heaps = read_tsv(openness / "heaps_fit_summary_v01.tsv")
    a_heaps = a_heaps[
        a_heaps["cohort_id"].isin(cohort_labels)
        & (a_heaps["universe"] == "assigned_non_short_dominated")
    ].copy()
    a_heaps["cohort_label"] = a_heaps["cohort_id"].map(cohort_labels)
    a_heaps.to_csv(SOURCE_DIR / "Figure2a_heaps_summary_v02.tsv", sep="\t", index=False)

    # Panel b: transparent family-universe audit plus frequency spectrum in the QC universe.
    og_qa = read_tsv(
        p_root / "20_rumen_pangenome" / "04_orthogroups" / "03_summary" / "phase10b_orthogroup_QA_v01.tsv"
    )
    og_metrics = dict(zip(og_qa["metric"], pd.to_numeric(og_qa["value"])))
    family_audit = pd.DataFrame(
        [
            {
                "category": "Assigned orthogroups",
                "family_count": int(og_metrics["orthofinder_assigned_families"]),
                "denominator": int(og_metrics["complete_family_universe"]),
                "fraction_of_complete_universe": og_metrics["orthofinder_assigned_families"] / og_metrics["complete_family_universe"],
                "interpretation": "Orthogroup-assigned families before short-protein filtering",
            },
            {
                "category": "Unassigned singleton families",
                "family_count": int(og_metrics["orthofinder_unassigned_families"]),
                "denominator": int(og_metrics["complete_family_universe"]),
                "fraction_of_complete_universe": og_metrics["orthofinder_unassigned_families"] / og_metrics["complete_family_universe"],
                "interpretation": "One unassigned protein per family in the complete family universe",
            },
            {
                "category": "Assigned, non-short-dominated families used for openness",
                "family_count": int(a_heaps.loc[a_heaps["cohort_id"] == "R146_ALL_MEMBER_CLUSTER", "final_cumulative_families"].iloc[0]),
                "denominator": int(og_metrics["complete_family_universe"]),
                "fraction_of_complete_universe": a_heaps.loc[a_heaps["cohort_id"] == "R146_ALL_MEMBER_CLUSTER", "final_cumulative_families"].iloc[0] / og_metrics["complete_family_universe"],
                "interpretation": "Primary quality-controlled family universe in panels a and b",
            },
        ]
    )
    family_audit.to_csv(SOURCE_DIR / "Figure2b_family_universe_audit_v02.tsv", sep="\t", index=False)

    strata = read_tsv(
        p_root / "20_rumen_pangenome" / "05_quality_aware_pangenome" / "01_prevalence" / "prevalence_strata_counts_v01.tsv"
    )
    strata = strata[
        strata["cohort_id"].isin(cohort_labels)
        & (strata["universe"] == "assigned_non_short_dominated")
    ].copy()
    stratum_labels = {
        "strict_core_100": "Strict core (100%)",
        "persistent_95_100": "Persistent (95-<100%)",
        "near_core_90_95": "Near core (90-<95%)",
        "shell_15_90": "Shell (15-<90%)",
        "cloud_2_15": "Cloud (2-<15%)",
        "rare_non_singleton_lt2": "Rare (>1 cluster, <2%)",
        "singleton_one_unit": "Singleton (1 cluster)",
        "absent": "Not detected",
    }
    strata["cohort_label"] = strata["cohort_id"].map(cohort_labels)
    strata["stratum_label"] = strata["prevalence_stratum"].map(stratum_labels)
    display_strata = {
        "strict_core_100": ">=90% prevalence",
        "persistent_95_100": ">=90% prevalence",
        "near_core_90_95": ">=90% prevalence",
        "shell_15_90": "Shell (15-<90%)",
        "cloud_2_15": "Cloud (2-<15%)",
        "rare_non_singleton_lt2": "Rare/singleton (<2%)",
        "singleton_one_unit": "Rare/singleton (<2%)",
        "absent": "Not detected",
    }
    display_order = {
        ">=90% prevalence": 1,
        "Shell (15-<90%)": 2,
        "Cloud (2-<15%)": 3,
        "Rare/singleton (<2%)": 4,
        "Not detected": 5,
    }
    strata["display_stratum"] = strata["prevalence_stratum"].map(display_strata)
    strata["display_order"] = strata["display_stratum"].map(display_order)
    strata["family_fraction"] = strata.groupby("cohort_id")["family_count"].transform(lambda s: s / s.sum())
    strata.to_csv(SOURCE_DIR / "Figure2b_quality_aware_frequency_spectrum_v02.tsv", sep="\t", index=False)

    # Panel c: genome completeness and observed family richness.
    per_genome = read_tsv(
        p_root / "20_rumen_pangenome" / "04_orthogroups" / "03_summary" / "per_genome_orthogroup_assignment_v01.tsv"
    )
    quality_labels = {
        "HQ_ANALYSIS_90_5": "HQ",
        "MQ_ANALYSIS_70_10": "MQ",
        "BELOW_MQ": "Below MQ",
    }
    per_genome["quality_label"] = per_genome["quality_tier"].map(quality_labels)
    if per_genome["quality_label"].isna().any():
        missing = sorted(per_genome.loc[per_genome["quality_label"].isna(), "quality_tier"].astype(str).unique())
        raise RuntimeError(f"Unmapped quality tiers: {missing}")
    per_genome.to_csv(SOURCE_DIR / "Figure2c_completeness_family_richness_v02.tsv", sep="\t", index=False)

    rho, p_value = spearmanr(per_genome["checkm2_completeness"], per_genome["families_present"])
    corr = pd.DataFrame(
        [{
            "comparison": "completeness_vs_families_present",
            "Spearman_rho": rho,
            "p_value": p_value,
            "n_genomes": len(per_genome),
        }]
    )
    corr.to_csv(SOURCE_DIR / "Figure2c_correlation_summary_v02.tsv", sep="\t", index=False)

    tier_summary = (
        per_genome.groupby(["quality_tier", "quality_label"], observed=True)
        .agg(
            genomes=("analysis_id", "size"),
            completeness_median=("checkm2_completeness", "median"),
            protein_count_median=("input_proteins", "median"),
            families_present_median=("families_present", "median"),
            assigned_fraction_median=("assigned_fraction", "median"),
        )
        .reset_index()
    )
    tier_summary.to_csv(SOURCE_DIR / "Figure2c_quality_tier_summary_v02.tsv", sep="\t", index=False)

    # Panel d: nested persistent-family evidence tiers.
    tier_raw = read_tsv(
        p_root / "20_rumen_pangenome" / "05_quality_aware_pangenome" / "02_completeness_adjusted" / "persistent_family_tier_summary_v01.tsv"
    )
    count_map = dict(zip(tier_raw["persistent_set"], pd.to_numeric(tier_raw["family_count"]).astype(int)))
    sc_ids = p_root / "20_rumen_pangenome" / "05_quality_aware_pangenome" / "04_single_copy" / "TierB_stable_single_copy_family_ids_v01.txt"
    stable_single_copy = sum(1 for line in sc_ids.read_text().splitlines() if line.strip())
    tier_d = pd.DataFrame(
        [
            {
                "set_id": "Tier_A",
                "display_label": "Tier A",
                "family_count": count_map["Tier_A_conservative_observed"],
                "incremental_count": count_map["Tier_A_conservative_observed"],
                "definition": "Observed prevalence >=95% in both the 85-cluster and 263-genome HQ/MQ cohorts",
                "interpretation": "Conservative observed persistent set",
            },
            {
                "set_id": "Tier_B",
                "display_label": "Tier B",
                "family_count": count_map["Tier_B_cross_cohort_adjusted"],
                "incremental_count": count_map["Tier_B_cross_cohort_adjusted"] - count_map["Tier_A_conservative_observed"],
                "definition": "Completeness-adjusted prevalence >=95% plus observed prevalence >=90% in both HQ/MQ cohorts",
                "interpretation": "Preferred persistent set",
            },
            {
                "set_id": "Tier_C",
                "display_label": "Tier C",
                "family_count": count_map["Tier_C_model_only_adjusted"],
                "incremental_count": count_map["Tier_C_model_only_adjusted"] - count_map["Tier_B_cross_cohort_adjusted"],
                "definition": "Completeness-adjusted cluster prevalence MLE >=95%",
                "interpretation": "Model-dependent sensitivity set",
            },
            {
                "set_id": "Tier_B_stable_single_copy",
                "display_label": "Stable single-copy subset",
                "family_count": stable_single_copy,
                "incremental_count": stable_single_copy,
                "definition": "Single-copy in >=95% of family-positive units in both HQ/MQ cohorts",
                "interpretation": "Subset of Tier B",
            },
        ]
    )
    tier_d.to_csv(SOURCE_DIR / "Figure2d_persistent_family_tiers_v02.tsv", sep="\t", index=False)

    # Panel e: phylogeny-aware MCRII accessory candidate modules with concise functional labels.
    modules = read_tsv(
        p_root / "20_rumen_pangenome" / "06_MCR_state_family_association" / "03_candidates" / "MCR_state_candidate_presence_pattern_modules_v01.tsv"
    )
    modules = modules[
        (modules["contrast_id"] == "MCRII_PRESENT_vs_MCRI_ONLY")
        & (~modules["contains_curated_MCR_family"].astype(bool))
        & modules["candidate_tiers"].isin(["Tier1_robust_phylogeny_supported", "Tier2_nominal_phylogeny_supported"])
    ].copy()

    annotations = read_tsv(a_root / "02_parsed" / "candidate_family_integrated_annotations_v01.tsv")
    ann_subset = annotations[annotations["family_id"].isin({f for s in modules["family_ids"] for f in s.split(";")})].copy()
    ann_subset.to_csv(PROV_DIR / "Figure2e_candidate_family_annotations_v02.tsv", sep="\t", index=False)

    label_map = {
        "OG0001484;OG0001522": ("FeGP biosynthesis: HcgC/HcgE", "Hmd/FeGP metabolism", 1),
        "OG0001523": ("FeGP biosynthesis: HcgG", "Hmd/FeGP metabolism", 2),
        "OG0001480": ("Hmd hydrogenase", "Hmd/FeGP metabolism", 3),
        "OG0001508": ("FeGP biosynthesis: HcgA", "Hmd/FeGP metabolism", 4),
        "OG0002535": ("HypA-like metallochaperone*", "MCRII-linked locus", 5),
        "OG0002163": ("ClpC-family AAA+ ATPase", "Protein homeostasis", 6),
        "OG0002344;OG0002376": ("Type III-A CRISPR: Csm1/Csm2", "CRISPR/defence", 7),
        "OG0002312;OG0002343": ("Type III-A CRISPR: Csm3/Csm4", "CRISPR/defence", 8),
        "OG0002490": ("CRISPR Cas6b-like protein", "CRISPR/defence", 9),
        "OG0001739": ("Sulfoacetaldehyde sulfurtransferase", "Other Tier 2", 10),
        "OG0002205": ("BREX BrxZ/PglZ", "Other Tier 2", 11),
        "OG0002543": ("DUF4314 protein", "Other Tier 2", 12),
    }
    missing_labels = sorted(set(modules["family_ids"]) - set(label_map))
    if missing_labels:
        raise RuntimeError(f"Missing concise labels for modules: {missing_labels}")

    module_rows = []
    for _, row in modules.iterrows():
        display, functional_group, display_order = label_map[row["family_ids"]]
        tier_label = "Tier 1" if row["candidate_tiers"].startswith("Tier1") else "Tier 2"
        case_count = int(round(float(row["case_prevalence"]) * 17))
        control_count = int(round(float(row["control_prevalence"]) * 59))
        family_ids = row["family_ids"].split(";")
        ann_rows = ann_subset[ann_subset["family_id"].isin(family_ids)]
        linked = bool((ann_rows["linkage_class_v01"] == "REPEATED_MCRII_NEIGHBORHOOD_LINKED").any())
        within20 = int(pd.to_numeric(ann_rows["MCRII_clusters_with_family_within20kb"], errors="coerce").fillna(0).max()) if len(ann_rows) else 0
        positive = int(pd.to_numeric(ann_rows["MCRII_positive_family_clusters"], errors="coerce").fillna(0).max()) if len(ann_rows) else 0
        module_rows.append({
            **row.to_dict(),
            "tier_label": tier_label,
            "module_label": display,
            "functional_group": functional_group,
            "display_order": display_order,
            "case_count": case_count,
            "case_total": 17,
            "control_count": control_count,
            "control_total": 59,
            "phylo_q_label": f"{float(row['minimum_phylo_bootstrap_q']):.3f}",
            "repeated_MCRII_neighborhood_linkage": linked,
            "MCRII_positive_clusters_from_annotation": positive,
            "MCRII_clusters_within20kb_from_annotation": within20,
            "linkage_note": "within 20 kb in 8/8 family-positive MCRII clusters" if linked else "distal or lineage-associated",
        })
    e = pd.DataFrame(module_rows).sort_values("display_order")
    e.to_csv(SOURCE_DIR / "Figure2e_MCRII_accessory_modules_v02.tsv", sep="\t", index=False)

    label_records = []
    for family_ids, (display, group, order) in label_map.items():
        labels = []
        for fid in family_ids.split(";"):
            hit = ann_subset[ann_subset["family_id"] == fid]
            if not hit.empty:
                labels.append(str(hit.iloc[0]["functional_label_v01"]))
        label_records.append({
            "family_ids": family_ids,
            "display_label": display,
            "functional_group": group,
            "display_order": order,
            "annotation_evidence": " | ".join(labels),
        })
    pd.DataFrame(label_records).sort_values("display_order").to_csv(
        PROV_DIR / "Figure2e_display_label_map_v02.tsv", sep="\t", index=False
    )

    # Frozen key metrics and validation checks used by figure, legend and Results text.
    primary = a_heaps[a_heaps["cohort_id"] == "R146_ALL_MEMBER_CLUSTER"].iloc[0]
    hqmq = a_heaps[a_heaps["cohort_id"] == "R85_HQMQ_CLUSTER"].iloc[0]
    key_metrics = {
        "input_genomes": len(per_genome),
        "ANI_clusters_all": 146,
        "ANI_clusters_HQMQ_supported": 85,
        "complete_family_universe": int(og_metrics["complete_family_universe"]),
        "assigned_orthogroups": int(og_metrics["orthofinder_assigned_families"]),
        "unassigned_singleton_families": int(og_metrics["orthofinder_unassigned_families"]),
        "assigned_non_short_dominated_families": int(primary["final_cumulative_families"]),
        "Tier_A_families": int(tier_d.loc[tier_d["set_id"] == "Tier_A", "family_count"].iloc[0]),
        "Tier_B_families": int(tier_d.loc[tier_d["set_id"] == "Tier_B", "family_count"].iloc[0]),
        "Tier_C_families": int(tier_d.loc[tier_d["set_id"] == "Tier_C", "family_count"].iloc[0]),
        "Tier_B_stable_single_copy": stable_single_copy,
        "completeness_richness_rho": float(rho),
        "completeness_richness_p": float(p_value),
        "primary_heaps_gamma": float(primary["heaps_gamma_median"]),
        "primary_heaps_gamma_q025": float(primary["heaps_gamma_q025"]),
        "primary_heaps_gamma_q975": float(primary["heaps_gamma_q975"]),
        "new_families_at_cluster146": float(primary["mean_families_added_by_final_unit"]),
        "HQMQ_heaps_gamma": float(hqmq["heaps_gamma_median"]),
        "MCRII_case_clusters": 17,
        "MCRI_only_control_clusters": 59,
        "Tier1_non_MCR_candidates": int(e.loc[e["tier_label"] == "Tier 1", "family_count"].sum()),
        "Tier2_non_MCR_candidates": int(e.loc[e["tier_label"] == "Tier 2", "family_count"].sum()),
        "Tier1_presence_patterns": int((e["tier_label"] == "Tier 1").sum()),
        "Tier2_presence_patterns": int((e["tier_label"] == "Tier 2").sum()),
        "minimum_nonMCR_phylo_q": float(e["minimum_phylo_bootstrap_q"].min()),
        "nonMCR_candidates_q_lt_0.05": int((e["minimum_phylo_bootstrap_q"] < 0.05).sum()),
        "HypA_case_clusters": int(e.loc[e["family_ids"] == "OG0002535", "case_count"].iloc[0]),
        "HypA_control_clusters": int(e.loc[e["family_ids"] == "OG0002535", "control_count"].iloc[0]),
        "HypA_linked_positive_clusters": int(e.loc[e["family_ids"] == "OG0002535", "MCRII_clusters_within20kb_from_annotation"].iloc[0]),
    }
    pd.DataFrame([{"metric": k, "value": v} for k, v in key_metrics.items()]).to_csv(
        QA_DIR / "Figure2_key_metrics_v02.tsv", sep="\t", index=False
    )

    expected = {
        "genome_scatter_447": len(per_genome) == 447,
        "panel_a_primary_endpoint_146": int(a_curve[a_curve["cohort_id"] == "R146_ALL_MEMBER_CLUSTER"]["sampled_units"].max()) == 146,
        "panel_a_HQMQ_endpoint_85": int(a_curve[a_curve["cohort_id"] == "R85_HQMQ_CLUSTER"]["sampled_units"].max()) == 85,
        "complete_family_universe_17673": key_metrics["complete_family_universe"] == 17673,
        "QC_family_universe_6777": key_metrics["assigned_non_short_dominated_families"] == 6777,
        "frequency_spectrum_totals_6777": all(strata.groupby("cohort_id")["family_count"].sum() == 6777),
        "tier_A_248": key_metrics["Tier_A_families"] == 248,
        "tier_B_683": key_metrics["Tier_B_families"] == 683,
        "tier_C_1147": key_metrics["Tier_C_families"] == 1147,
        "stable_single_copy_162": key_metrics["Tier_B_stable_single_copy"] == 162,
        "MCRII_modules_12": len(e) == 12,
        "Tier1_families_12": key_metrics["Tier1_non_MCR_candidates"] == 12,
        "Tier2_families_3": key_metrics["Tier2_non_MCR_candidates"] == 3,
        "Tier1_patterns_9": key_metrics["Tier1_presence_patterns"] == 9,
        "Tier2_patterns_3": key_metrics["Tier2_presence_patterns"] == 3,
        "HypA_8_vs_0": key_metrics["HypA_case_clusters"] == 8 and key_metrics["HypA_control_clusters"] == 0,
        "HypA_linked_8_of_8": key_metrics["HypA_linked_positive_clusters"] == 8,
        "no_nonMCR_q_lt_0.05": key_metrics["nonMCR_candidates_q_lt_0.05"] == 0,
    }
    pd.DataFrame([{"check": k, "passed": bool(v)} for k, v in expected.items()]).to_csv(
        QA_DIR / "Figure2_expected_checks_v02.tsv", sep="\t", index=False
    )
    failed = [k for k, v in expected.items() if not v]
    if failed:
        raise RuntimeError(f"Figure 2 v02 validation failed: {failed}")

# Input fingerprint is generated outside the temporary extraction context.
input_fingerprints = pd.DataFrame([
    {"relative_path": str(PANGENOME_ARCHIVE.relative_to(PACKAGE_DIR)), "size_bytes": PANGENOME_ARCHIVE.stat().st_size, "sha256": sha256(PANGENOME_ARCHIVE)},
    {"relative_path": str(ANNOTATION_ARCHIVE.relative_to(PACKAGE_DIR)), "size_bytes": ANNOTATION_ARCHIVE.stat().st_size, "sha256": sha256(ANNOTATION_ARCHIVE)},
])
input_fingerprints.to_csv(PROV_DIR / "Figure2_input_fingerprints_v02.tsv", sep="\t", index=False)

claims = pd.DataFrame([
    ["F2-C01", "447 genomes were analysed", "Figure2c_completeness_family_richness_v02.tsv", "row count"],
    ["F2-C02", "The complete family universe contains 17,673 families", "Figure2b_family_universe_audit_v02.tsv", "denominator"],
    ["F2-C03", "The primary QC family universe contains 6,777 families", "Figure2b_family_universe_audit_v02.tsv", "family_count for assigned, non-short-dominated category"],
    ["F2-C04", "Completeness correlates with observed family richness (rho=0.923)", "Figure2c_correlation_summary_v02.tsv", "Spearman_rho"],
    ["F2-C05", "Tier A/B/C contain 248/683/1,147 families", "Figure2d_persistent_family_tiers_v02.tsv", "family_count"],
    ["F2-C06", "The pangenome remains open (gamma=0.328)", "Figure2a_heaps_summary_v02.tsv", "heaps_gamma_median"],
    ["F2-C07", "The final ANI cluster adds 10.6 families on average", "Figure2a_heaps_summary_v02.tsv", "mean_families_added_by_final_unit"],
    ["F2-C08", "Twelve Tier-1 families collapse into nine presence patterns", "Figure2e_MCRII_accessory_modules_v02.tsv", "Tier 1 family_count sum and row count"],
    ["F2-C09", "No non-MCR candidate reaches phylogenetic-bootstrap q<0.05", "Figure2e_MCRII_accessory_modules_v02.tsv", "minimum_phylo_bootstrap_q"],
    ["F2-C10", "OG0002535 occurs in 8/17 MCRII-positive and 0/59 MCRI-only clusters", "Figure2e_MCRII_accessory_modules_v02.tsv", "case_count/control_count"],
    ["F2-C11", "OG0002535 is MCRII-neighbourhood linked in all eight positive clusters", "Figure2e_MCRII_accessory_modules_v02.tsv", "MCRII_clusters_within20kb_from_annotation"],
], columns=["claim_id", "claim", "source_table", "source_field_or_rule"])
claims.to_csv(PROV_DIR / "Figure2_claims_source_map_v02.tsv", sep="\t", index=False)

print(f"[DONE] Figure 2 v02 source data rebuilt in {SOURCE_DIR}")
