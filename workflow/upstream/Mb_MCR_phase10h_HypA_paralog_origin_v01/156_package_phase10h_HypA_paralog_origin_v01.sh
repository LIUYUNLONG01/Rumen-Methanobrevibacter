#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10h_HypA_paralog_origin_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/10_HypA_paralog_origin"

REQUIRED=(
  "${BASE}/00_QA/phase10h_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10h_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10h_HypA_paralog_origin_QA_v01.tsv"
  "${BASE}/00_QA/phase10h_expected_checks_v01.tsv"
  "${BASE}/01_inputs/K04651_HypA_398_protein_haplotype_assignments_v01.tsv"
  "${BASE}/01_inputs/K04651_HypA_haplotype_registry_v01.tsv"
  "${BASE}/01_inputs/K04651_HypA_copy_architecture_by_genome_v01.tsv"
  "${BASE}/01_inputs/K04651_HypA_copy_architecture_by_cluster_v01.tsv"
  "${BASE}/01_inputs/HypA_MCRII_species_tree_trait_matrix_v01.tsv"
  "${BASE}/02_regulatory_sequences/HypA_mcrB_regulatory_interval_registry_v01.tsv"
  "${BASE}/02_regulatory_sequences/HypA_mcrB_full_intergenic_oriented_v01.fna"
  "${BASE}/02_regulatory_sequences/HypA_mcrB_full_intergenic_alignment_v01.fna"
  "${BASE}/02_regulatory_sequences/HypA_upstream_300bp_alignment_v01.fna"
  "${BASE}/02_regulatory_sequences/mcrB_upstream_300bp_alignment_v01.fna"
  "${BASE}/02_regulatory_sequences/regulatory_alignment_conservation_summary_v01.tsv"
  "${BASE}/02_regulatory_sequences/regulatory_alignment_position_conservation_v01.tsv"
  "${BASE}/02_regulatory_sequences/MCRII_HypA_8_corrected_core_synteny_signatures_v01.tsv"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_all_haplotype_sequences_v01.faa"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_all_haplotype_alignment_v01.faa"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_all_haplotype_tree_v01.treefile"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_haplotype_sequence_features_v01.tsv"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_haplotype_pairwise_identity_v01.tsv"
  "${BASE}/03_HypA_paralog_phylogeny/K04651_HypA_identity_summary_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/species_tree_trait_clade_origin_summary_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/MCRII_linked_HypA_trait_association_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/HypA_McrA_exact_8factorial_distance_permutation_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/MCRII_linked_vs_unlinked_targeted_KO_associations_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/MCRII_linked_vs_unlinked_module_burden_v01.tsv"
  "${BASE}/04_origin_and_conditional_modules/linked_HypA_secondary_MCRII_traits_v01.tsv"
  "${BASE}/05_summary/phase10h_key_findings_v01.tsv"
  "${BASE}/05_summary/phase10h_interpretation_framework_v01.md"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${BASE}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10H package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10H package:"
echo "${OUT}"
