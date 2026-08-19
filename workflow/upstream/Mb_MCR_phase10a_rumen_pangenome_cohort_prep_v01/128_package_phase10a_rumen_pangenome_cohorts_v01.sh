#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10a_rumen_pangenome_cohorts_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome"

REQUIRED=(
  "${BASE}/00_manifest/rumen447_master_manifest_v01.tsv"
  "${BASE}/00_manifest/cohort_membership_matrix_v01.tsv"
  "${BASE}/00_manifest/pangenome_cohort_registry_v01.tsv"
  "${BASE}/00_manifest/pangenome_analysis_design_v01.md"
  "${BASE}/00_manifest/R447_ALL_TARGET_manifest_v01.tsv"
  "${BASE}/00_manifest/R263_HQMQ_manifest_v01.tsv"
  "${BASE}/00_manifest/R146_CLUSTER_REP_manifest_v01.tsv"
  "${BASE}/00_manifest/R78_CLUSTER_REP_HQMQ_manifest_v01.tsv"
  "${BASE}/00_manifest/R146_MCR_CONTEXT_REP_manifest_v01.tsv"
  "${BASE}/02_audit/per_genome_input_audit_v01.tsv"
  "${BASE}/02_audit/phase10a_rumen_pangenome_input_QA_v01.tsv"
  "${BASE}/02_audit/phase10a_expected_checks_v01.tsv"
  "${BASE}/02_audit/quality_counts_by_cohort_v01.tsv"
  "${BASE}/02_audit/MCR_state_counts_by_cohort_v01.tsv"
  "${BASE}/02_audit/GTDB_species_counts_by_cohort_v01.tsv"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" \
  "${BASE}/00_manifest" \
  "${BASE}/02_audit"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10A package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10A package:"
echo "${OUT}"
