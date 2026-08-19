#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PAN_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_pangenome}"
WINDOW_BP="${3:-20000}"

PYTHON="${PAN_ENV}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/140_map_candidate_families_to_MCR_neighborhoods_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/142_package_phase10e_candidate_neighborhoods_v01.sh"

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

echo "[STEP 1/2] Mapping candidate families to MCR loci and extracting sequences."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --window-bp "${WINDOW_BP}"

echo "[STEP 2/2] Packaging Phase 10E outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10E completed."
