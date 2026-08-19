#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"

PYTHON="${ANNOTATION_ENV}/bin/python"
ANALYZE="${ANALYSIS_DIR}/90_scripts/175_analyze_phase10l_mosaic_promoter_freeze_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/176_package_phase10l_mosaic_promoter_freeze_v01.sh"

for path in \
  "${PYTHON}" \
  "${ANALYZE}" \
  "${PACKAGE}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Freezing mosaic ancestry, corrected motifs and true boundaries."

"${PYTHON}" \
  "${ANALYZE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --window-bp 300 \
  --step-bp 50 \
  --recipient-site-bp 1200

echo "[STEP 2/2] Packaging Phase 10L outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10L completed."
