#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PAN_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_pangenome}"
REPLICATES="${3:-500}"
SEED="${4:-20260729}"

PYTHON="${PAN_ENV}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/134_analyze_quality_aware_pangenome_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/136_package_phase10c_quality_aware_pangenome_v01.sh"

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

echo "[STEP 1/2] Running quality-aware pangenome analysis."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --replicates "${REPLICATES}" \
  --seed "${SEED}"

echo "[STEP 2/2] Packaging Phase 10C outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10C completed."
