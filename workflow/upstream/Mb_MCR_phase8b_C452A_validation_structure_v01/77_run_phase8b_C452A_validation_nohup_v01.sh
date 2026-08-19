#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"

PYTHON="${CORE_ENV}/bin/python"

SCRIPT="${ANALYSIS_DIR}/90_scripts/76_validate_C452A_and_structure_map_v01.py"
REFERENCE_FASTA="${ANALYSIS_DIR}/90_scripts/1MRO_McrA_reference_v01.fasta"
REFERENCE_SITES="${ANALYSIS_DIR}/90_scripts/McrA_reference_PTM_sites_v01.tsv"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/78_package_phase8b_C452A_v01.sh"

for path in \
  "${PYTHON}" \
  "${SCRIPT}" \
  "${REFERENCE_FASTA}" \
  "${REFERENCE_SITES}" \
  "${PACKAGE_SCRIPT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Validating C452A codons and mapping structure sites."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --reference-fasta "${REFERENCE_FASTA}" \
  --reference-sites "${REFERENCE_SITES}"

echo "[STEP 2/2] Packaging Phase 8B results."

bash \
  "${PACKAGE_SCRIPT}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 8B completed."
