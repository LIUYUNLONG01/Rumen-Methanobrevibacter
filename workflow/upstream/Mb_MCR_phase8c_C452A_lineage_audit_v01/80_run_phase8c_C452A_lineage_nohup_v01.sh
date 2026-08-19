#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"

PYTHON="${CORE_ENV}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/79_audit_MCRII_C452_codon_lineage_v01.py"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/81_package_phase8c_C452A_lineage_v01.sh"

for path in \
  "${PYTHON}" \
  "${SCRIPT}" \
  "${PACKAGE_SCRIPT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Auditing all MCRII/MrtA-like C452 codons."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 2/2] Packaging Phase 8C results."

bash \
  "${PACKAGE_SCRIPT}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 8C completed."
