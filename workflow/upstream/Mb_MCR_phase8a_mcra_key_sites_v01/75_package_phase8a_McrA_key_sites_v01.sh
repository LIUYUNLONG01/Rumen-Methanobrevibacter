#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8a_McrA_key_sites_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

RESULT_DIR="11_mcra_key_sites"

REQUIRED=(
  "${RESULT_DIR}/01_tables/McrA_reference_PTM_site_mapping_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_alignment_column_statistics_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_MCRI_MCRII_fixed_differences_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_MCRI_MCRII_diagnostic_sites_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_PTM_site_conservation_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_PTM_site_variant_haplotypes_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA242_PTM_variant_proteins_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_PTM_neighborhood_variation_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA_candidate_functional_variants_ranked_v01.tsv"
  "${RESULT_DIR}/01_tables/Methanobrevibacter_experimental_priority_clusters_v01.tsv"
  "${RESULT_DIR}/01_tables/phase8a_McrA_key_site_QA_summary_v01.tsv"
  "${RESULT_DIR}/03_itol/itol_McrA69_PTM_parent_variants_v01.txt"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

ITEMS=("${REQUIRED[@]}")

if [[ -d "${RESULT_DIR}/02_figures" ]]; then
  ITEMS+=("${RESULT_DIR}/02_figures")
fi

mkdir -p "00_docs"

tar -czf "${OUT}" "${ITEMS[@]}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 8A result package:"
echo "${OUT}"
