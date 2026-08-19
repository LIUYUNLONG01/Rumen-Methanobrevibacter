#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PANGENOME_ROOT="${2:-${HOME}/liuyunlong/archaea/Methanobrevibacter_pangenome}"
CORE_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_core}"
NEIGHBORHOOD_BP="${4:-10000}"

PYTHON="${CORE_ENV}/bin/python"

RESOLVE_SCRIPT="${ANALYSIS_DIR}/90_scripts/82_resolve_C452A_candidate_contigs_v01.py"
METADATA_SCRIPT="${ANALYSIS_DIR}/90_scripts/83_discover_C452A_read_accessions_v01.py"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/85_package_phase8d_candidate_validation_v01.sh"

for path in \
  "${PYTHON}" \
  "${RESOLVE_SCRIPT}" \
  "${METADATA_SCRIPT}" \
  "${PACKAGE_SCRIPT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/3] Resolving complete candidate contigs and locus neighborhoods."

"${PYTHON}" \
  "${RESOLVE_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --neighborhood-bp "${NEIGHBORHOOD_BP}"

echo "[STEP 2/3] Discovering original read accessions from project metadata."

"${PYTHON}" \
  "${METADATA_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --pangenome-root "${PANGENOME_ROOT}"

echo "[STEP 3/3] Packaging Phase 8D results."

bash \
  "${PACKAGE_SCRIPT}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 8D completed."
