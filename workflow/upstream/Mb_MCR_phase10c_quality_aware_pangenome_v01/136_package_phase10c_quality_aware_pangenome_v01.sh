#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10c_quality_aware_pangenome_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/05_quality_aware_pangenome"

REQUIRED=(
  "${BASE}/00_QA/phase10c_quality_aware_pangenome_QA_v01.tsv"
  "${BASE}/00_QA/phase10c_expected_checks_v01.tsv"
  "${BASE}/00_QA/short_protein_family_QA_v01.tsv"
  "${BASE}/01_prevalence/family_quality_prevalence_summary_v01.tsv.gz"
  "${BASE}/01_prevalence/prevalence_strata_counts_v01.tsv"
  "${BASE}/01_prevalence/prevalence_threshold_counts_v01.tsv"
  "${BASE}/02_completeness_adjusted/cluster_core_detection_probabilities_v01.tsv"
  "${BASE}/02_completeness_adjusted/completeness_adjusted_cluster_prevalence_v01.tsv.gz"
  "${BASE}/02_completeness_adjusted/persistent_family_tier_summary_v01.tsv"
  "${BASE}/02_completeness_adjusted/completeness_adjusted_model_description_v01.md"
  "${BASE}/03_openness/pangenome_accumulation_replicates_v01.tsv.gz"
  "${BASE}/03_openness/pangenome_accumulation_curve_summary_v01.tsv"
  "${BASE}/03_openness/heaps_fit_replicates_v01.tsv"
  "${BASE}/03_openness/heaps_fit_summary_v01.tsv"
  "${BASE}/04_single_copy/persistent_single_copy_family_summary_v01.tsv"
  "${BASE}/04_single_copy/TierB_stable_single_copy_family_ids_v01.txt"
  "${BASE}/05_summary/phase10c_key_findings_v01.tsv"
  "${BASE}/05_summary/completeness_orthogroup_richness_correlations_v01.tsv"
  "${BASE}/05_summary/orthogroup_richness_by_quality_tier_v01.tsv"
  "${BASE}/05_summary/phase10c_interpretation_framework_v01.md"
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
  echo "[ERROR] Phase 10C package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10C package:"
echo "${OUT}"
