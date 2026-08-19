#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase6a_quality_representatives_${STAMP}.tar.gz"

tar -czf "${OUT}" -C "${ANALYSIS_DIR}" \
  "08_quality_taxonomy/01_checkm2_all1119/quality_report.tsv" \
  "08_quality_taxonomy/01_checkm2_all1119/checkm2_run_metadata.tsv" \
  "08_quality_taxonomy/02_quality_master" \
  "08_quality_taxonomy/03_final_representatives/ANI99_AF50_final_representatives_v01.tsv" \
  "08_quality_taxonomy/03_final_representatives/ANI99_AF50_final_cluster_members_v01.tsv" \
  "08_quality_taxonomy/03_final_representatives/ANI99_AF50_final_representative_QA_v01.tsv" \
  "08_quality_taxonomy/03_final_representatives/GTDB_input_manifest_v01.tsv" \
  "08_quality_taxonomy/03_final_representatives/final_representative_selection_summary_v01.tsv"

echo "${OUT}"
