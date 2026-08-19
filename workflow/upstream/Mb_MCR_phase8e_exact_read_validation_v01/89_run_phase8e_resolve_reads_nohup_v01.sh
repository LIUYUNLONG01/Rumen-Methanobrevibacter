#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PANGENOME_ROOT="${2:-${HOME}/liuyunlong/archaea/Methanobrevibacter_pangenome}"
CORE_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_core}"
TIMEOUT="${4:-45}"

PYTHON="${CORE_ENV}/bin/python"

RESOLVER="${ANALYSIS_DIR}/90_scripts/86_resolve_exact_C452A_read_links_v01.py"
PREPARE="${ANALYSIS_DIR}/90_scripts/87_prepare_C452A_read_mapping_inputs_v01.py"

for path in "${PYTHON}" "${RESOLVER}" "${PREPARE}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Resolving exact assembly/sample/run links."

"${PYTHON}" \
  "${RESOLVER}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --pangenome-root "${PANGENOME_ROOT}" \
  --timeout-seconds "${TIMEOUT}"

echo "[STEP 2/2] Preparing mapping references for exact single-run candidates."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[DONE] Phase 8E read-link resolution completed."
