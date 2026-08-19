#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8b_C452A_validation_structure_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

RESULT_DIR="12_C452A_validation_structure"

REQUIRED=(
  "${RESULT_DIR}/01_tables/C452A_variant_clade_summary_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_variant_codon_validation_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_variant_pairwise_CDS_identity_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA_fixed_differences_1MRO_structure_map_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA_fixed_differences_near_PTM_1MRO_v01.tsv"
  "${RESULT_DIR}/01_tables/McrA69_PTM_variant_matrix_v02.tsv"
  "${RESULT_DIR}/01_tables/C452A_experimental_validation_panel_v01.tsv"
  "${RESULT_DIR}/01_tables/phase8b_C452A_validation_QA_summary_v01.tsv"
  "${RESULT_DIR}/02_sequences/C452A_variants_and_controls_McrA_v01.faa"
  "${RESULT_DIR}/02_sequences/C452A_variants_and_controls_McrA_CDS_v01.fna"
  "${RESULT_DIR}/03_structure/1MRO_McrA_PTM_and_lineage_sites_v01.cxc"
  "${RESULT_DIR}/04_figures/McrA_variation_landscape_v02.svg"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${RESULT_DIR}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 8B result package:"
echo "${OUT}"
