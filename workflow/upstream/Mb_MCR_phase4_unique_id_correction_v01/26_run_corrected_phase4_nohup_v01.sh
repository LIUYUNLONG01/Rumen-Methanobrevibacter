#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
DB_TAG="${3:-kofam_download_20260715}"
PRODIGAL_JOBS="${4:-16}"
MODEL_JOBS="${5:-5}"
CPUS_PER_MODEL="${6:-6}"
MAX_SPAN="${7:-25000}"

PYTHON="${ENV_PREFIX}/bin/python"

"${PYTHON}" "${ANALYSIS_DIR}/90_scripts/19_audit_existing_protein_ids.py" \
  --analysis-dir "${ANALYSIS_DIR}"

bash "${ANALYSIS_DIR}/90_scripts/20_run_prodigal_unique_nohup_v01.sh" \
  "${ANALYSIS_DIR}" "${ENV_PREFIX}" "${PRODIGAL_JOBS}"

bash "${ANALYSIS_DIR}/90_scripts/21_collect_unique_proteins_v01.sh" \
  "${ANALYSIS_DIR}"

bash "${ANALYSIS_DIR}/90_scripts/22_run_kofam_unique_nohup_v01.sh" \
  "${ANALYSIS_DIR}" "${ENV_PREFIX}" "${DB_TAG}" \
  "${MODEL_JOBS}" "${CPUS_PER_MODEL}"

bash "${ANALYSIS_DIR}/90_scripts/23_run_parse_operon_unique_v03.sh" \
  "${ANALYSIS_DIR}" "${ENV_PREFIX}" "${DB_TAG}" "${MAX_SPAN}"

bash "${ANALYSIS_DIR}/90_scripts/25_package_corrected_phase4_results.sh" \
  "${ANALYSIS_DIR}"

echo "[DONE] Corrected unique-ID Phase 4 pipeline completed."
