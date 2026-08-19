#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10d_MCR_family_associations_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/06_MCR_state_family_association"

REQUIRED=(
  "${BASE}/00_QA/phase10d_MCR_family_association_QA_v01.tsv"
  "${BASE}/00_QA/phase10d_expected_checks_v01.tsv"
  "${BASE}/01_design/contrast_registry_v01.tsv"
  "${BASE}/01_design/cluster_trait_phylogenetic_covariates_v01.tsv"
  "${BASE}/01_design/species_tree_PCoA_eigenvalues_v01.tsv"
  "${BASE}/01_design/curated_MCR_family_map_v01.tsv"
  "${BASE}/01_design/phylogenetic_matched_pairs_all_contrasts_v01.tsv"
  "${BASE}/02_associations/MCRII_PRESENT_vs_MCRI_ONLY_family_associations_v01.tsv.gz"
  "${BASE}/02_associations/DUAL_vs_MCRI_ONLY_family_associations_v01.tsv.gz"
  "${BASE}/02_associations/MCRII_ONLY_vs_MCRI_ONLY_family_associations_v01.tsv.gz"
  "${BASE}/02_associations/C452A_vs_CANONICAL_MCRII_family_associations_v01.tsv.gz"
  "${BASE}/02_associations/MCRDG_FUSION_vs_OTHER_MCRII_family_associations_v01.tsv.gz"
  "${BASE}/03_candidates/MCR_state_candidate_families_v01.tsv"
  "${BASE}/03_candidates/MCR_state_candidate_presence_pattern_modules_v01.tsv"
  "${BASE}/03_candidates/candidate_tier_counts_by_contrast_v01.tsv"
  "${BASE}/04_summary/contrast_phylogenetic_diagnostics_v01.tsv"
  "${BASE}/04_summary/phase10d_key_findings_v01.tsv"
  "${BASE}/04_summary/phase10d_interpretation_framework_v01.md"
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
  echo "[ERROR] Phase 10D package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10D package:"
echo "${OUT}"
