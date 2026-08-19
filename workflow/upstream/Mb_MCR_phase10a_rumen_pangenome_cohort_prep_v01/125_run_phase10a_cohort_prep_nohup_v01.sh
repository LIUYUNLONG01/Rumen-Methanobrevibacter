#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
THREADS="${3:-8}"
LINK_MODE="${4:-symlink}"

PYTHON="${CORE_ENV}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/124_prepare_rumen_pangenome_cohorts_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/127_package_phase10a_rumen_pangenome_cohorts_v01.sh"

for path in \
  "${PYTHON}" \
  "${SCRIPT}" \
  "${PACKAGE}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Freezing and auditing pangenome cohorts."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --threads "${THREADS}" \
  --link-mode "${LINK_MODE}"

echo "[STEP 2/2] Packaging Phase 10A audit outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10A completed."
