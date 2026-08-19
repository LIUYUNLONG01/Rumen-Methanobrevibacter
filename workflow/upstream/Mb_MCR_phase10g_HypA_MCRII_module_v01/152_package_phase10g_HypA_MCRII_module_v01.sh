#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10g_HypA_MCRII_module_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/09_HypA_MCRII_module"

REQUIRED=(
  "${BASE}/00_QA/phase10g_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10g_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10g_HypA_MCRII_module_QA_v01.tsv"
  "${BASE}/00_QA/phase10g_expected_checks_v01.tsv"
  "${BASE}/01_inputs/MCRII_HypA_8_locus_representatives_v01.tsv"
  "${BASE}/01_inputs/HypA_McrA_cluster_pair_registry_v01.tsv"
  "${BASE}/01_inputs/OG0002535_16_protein_haplotype_assignments_v01.tsv"
  "${BASE}/01_inputs/OG0002535_haplotype_registry_v01.tsv"
  "${BASE}/01_inputs/MCRII_McrA_exact_haplotype_registry_v01.tsv"
  "${BASE}/01_inputs/OG0002535_haplotype_sequences_v01.faa"
  "${BASE}/01_inputs/MCRII_McrA_exact_haplotype_sequences_v01.faa"
  "${BASE}/01_inputs/MCRII_HypA_8_selected_neighborhood_genes_v01.tsv"
  "${BASE}/01_inputs/MCRII_HypA_8_neighborhood_proteins_v01.faa"
  "${BASE}/01_inputs/selected_hydrogenase_methanogenesis_KOfam_profiles_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/00_raw/targeted_KOfam_tblout_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/00_raw/targeted_KOfam_domtblout_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/targeted_KOfam_threshold_protein_hits_v01.tsv.gz"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/targeted_KOfam_family_assignments_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/targeted_KOfam_cluster_presence_matrix_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/targeted_KO_MCRII_vs_MCRI_associations_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/targeted_module_burden_associations_v01.tsv"
  "${BASE}/02_targeted_hydrogenase_scan/01_parsed/K04651_HypA_family_diversity_v01.tsv"
  "${BASE}/03_neighborhood_annotation/00_raw/neighborhood_kofam_detail_v01.tsv"
  "${BASE}/03_neighborhood_annotation/00_raw/neighborhood_pfam_domtblout_v01.tsv"
  "${BASE}/03_neighborhood_annotation/00_raw/neighborhood_swissprot_hits_v01.tsv"
  "${BASE}/03_neighborhood_annotation/01_parsed/MCRII_HypA_8_neighborhood_integrated_annotations_v01.tsv"
  "${BASE}/03_neighborhood_annotation/01_parsed/MCRII_HypA_8_normalized_synteny_annotation_v01.tsv"
  "${BASE}/03_neighborhood_annotation/01_parsed/MCRII_HypA_8_locus_synteny_summary_v01.tsv"
  "${BASE}/04_phylogeny/OG0002535_haplotype_alignment_v01.faa"
  "${BASE}/04_phylogeny/OG0002535_haplotype_tree_v01.treefile"
  "${BASE}/04_phylogeny/MCRII_McrA_exact_haplotype_alignment_v01.faa"
  "${BASE}/04_phylogeny/MCRII_McrA_haplotype_tree_v01.treefile"
  "${BASE}/04_phylogeny/HypA_McrA_species_pairwise_distances_v01.tsv"
  "${BASE}/04_phylogeny/HypA_McrA_species_distance_correlations_v01.tsv"
  "${BASE}/05_summary/phase10g_key_findings_v01.tsv"
  "${BASE}/05_summary/phase10g_interpretation_framework_v01.md"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" \
  --exclude="${BASE}/00_tmp" \
  "${BASE}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10G package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10G package:"
echo "${OUT}"
