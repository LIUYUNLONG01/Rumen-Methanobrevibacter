#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10f_candidate_annotation_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/08_candidate_functional_annotation"

REQUIRED=(
  "${BASE}/00_environment/database_versions_v01.tsv"
  "${BASE}/00_environment/downloaded_database_SHA256_v01.txt"
  "${BASE}/01_raw/kofam_detail_v01.tsv"
  "${BASE}/01_raw/pfam_domtblout_v01.tsv"
  "${BASE}/01_raw/swissprot_hits_v01.tsv"
  "${BASE}/02_parsed/candidate_family_integrated_annotations_v01.tsv"
  "${BASE}/02_parsed/formal_candidate_integrated_annotations_v01.tsv"
  "${BASE}/02_parsed/candidate_KOfam_all_hits_v01.tsv"
  "${BASE}/02_parsed/candidate_Pfam_all_domains_v01.tsv"
  "${BASE}/02_parsed/candidate_SwissProt_all_hits_v01.tsv"
  "${BASE}/02_parsed/OG0002535_integrated_annotation_v01.tsv"
  "${BASE}/02_parsed/OG0002535_MCRII_neighborhood_instances_v01.tsv"
  "${BASE}/02_parsed/annotation_confidence_counts_v01.tsv"
  "${BASE}/02_parsed/phase10f_candidate_annotation_QA_v01.tsv"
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
  echo "[ERROR] Phase 10F package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10F package:"
echo "${OUT}"
