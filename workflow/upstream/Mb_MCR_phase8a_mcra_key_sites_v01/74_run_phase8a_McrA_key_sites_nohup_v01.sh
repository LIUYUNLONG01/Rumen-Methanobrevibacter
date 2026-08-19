#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"

PYTHON="${CORE_ENV}/bin/python"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ANALYSIS_SCRIPT="${ANALYSIS_DIR}/90_scripts/73_analyze_McrA_key_sites_v01.py"
REFERENCE_FASTA="${ANALYSIS_DIR}/90_scripts/1MRO_McrA_reference_v01.fasta"
REFERENCE_SITES="${ANALYSIS_DIR}/90_scripts/McrA_reference_PTM_sites_v01.tsv"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/75_package_phase8a_McrA_key_sites_v01.sh"

for path in \
  "${PYTHON}" \
  "${ANALYSIS_SCRIPT}" \
  "${REFERENCE_FASTA}" \
  "${REFERENCE_SITES}" \
  "${PACKAGE_SCRIPT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Analyzing McrA active-site/PTM key residues."

"${PYTHON}" \
  "${ANALYSIS_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --reference-fasta "${REFERENCE_FASTA}" \
  --reference-sites "${REFERENCE_SITES}" \
  --mcri-reference-haplotype MCRA_HAP0112 \
  --neighborhood-aa 10

echo "[STEP 2/2] Packaging Phase 8A results."

bash \
  "${PACKAGE_SCRIPT}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 8A completed."
