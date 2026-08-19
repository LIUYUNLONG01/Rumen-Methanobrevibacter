#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
DB_TAG="${3:-kofam_download_20260715}"
MAX_SPAN="${4:-25000}"
PYTHON="${ENV_PREFIX}/bin/python"

"${PYTHON}" "${ANALYSIS_DIR}/90_scripts/23_parse_kofam_unique_v03.py" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --db-tag "${DB_TAG}"

"${PYTHON}" "${ANALYSIS_DIR}/90_scripts/24_summarize_mcr_operons_unique_v03.py" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --max-operon-span-bp "${MAX_SPAN}"
