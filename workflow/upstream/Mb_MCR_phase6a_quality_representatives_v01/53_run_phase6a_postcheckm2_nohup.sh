#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_quality}"

PYTHON="${ENV_PREFIX}/bin/python"

"${PYTHON}" \
  "${ANALYSIS_DIR}/90_scripts/50_merge_quality_assembly_mcr.py" \
  --analysis-dir "${ANALYSIS_DIR}"

"${PYTHON}" \
  "${ANALYSIS_DIR}/90_scripts/51_select_quality_aware_representatives.py" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --ani-threshold 99 \
  --af-threshold 50

bash \
  "${ANALYSIS_DIR}/90_scripts/52_package_phase6a_results.sh" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 6A quality integration completed."
