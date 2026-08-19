#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase4_corrected_unique_ids_${STAMP}.tar.gz"

tar -czf "${OUT}" -C "${ANALYSIS_DIR}" \
  "04_qc/02_protein_id_audit" \
  "05_mcr_extraction_v2_unique_ids/02_combined_proteins/unique_protein_collection_summary.tsv" \
  "05_mcr_extraction_v2_unique_ids/02_combined_proteins/all_snapshot_v10_unique_proteins.faa.sha256" \
  "05_mcr_extraction_v2_unique_ids/03_kofam_search/status" \
  "05_mcr_extraction_v2_unique_ids/04_mcr_hits" \
  "05_mcr_extraction_v2_unique_ids/05_operon_summary" \
  "00_db/kofam_download_20260715/mcr_target_profiles/mcr_target_thresholds.tsv" \
  "99_logs/kofam_unique_parallel" \
  "99_logs/kofam_unique_workers"

echo "${OUT}"
