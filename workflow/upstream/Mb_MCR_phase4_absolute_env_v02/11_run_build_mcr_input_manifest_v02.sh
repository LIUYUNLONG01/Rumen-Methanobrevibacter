#!/usr/bin/env bash
set -Eeuo pipefail

SOURCE_DIR="${1:-${HOME}/liuyunlong/projects/Methanobrevibacter_rumen_source_v10}"
ANALYSIS_DIR="${2:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${3:-${HOME}/anaconda3/envs/mb_mcr_core}"

PYTHON_EXE="${ENV_PREFIX}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/11_build_mcr_input_manifest.py"
LOG_DIR="${ANALYSIS_DIR}/99_logs"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"

[[ -x "${PYTHON_EXE}" ]] || {
  echo "[ERROR] Python executable missing: ${PYTHON_EXE}" >&2
  exit 2
}
[[ -f "${SCRIPT}" ]] || {
  echo "[ERROR] Manifest script missing: ${SCRIPT}" >&2
  exit 2
}
[[ -d "${SOURCE_DIR}" ]] || {
  echo "[ERROR] Source snapshot missing: ${SOURCE_DIR}" >&2
  exit 2
}

mkdir -p "${LOG_DIR}"

"${PYTHON_EXE}" "${SCRIPT}" \
  --source-dir "${SOURCE_DIR}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  2>&1 | tee "${LOG_DIR}/11_build_mcr_input_manifest_v02_${STAMP}.log"

SUMMARY="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_summary.tsv"
ERRORS="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_errors_v01.tsv"

[[ -s "${SUMMARY}" ]] || {
  echo "[ERROR] Summary was not created: ${SUMMARY}" >&2
  exit 3
}

echo
echo "[DONE] MCR input manifest created."
column -t -s $'\t' "${SUMMARY}"

if [[ -s "${ERRORS}" ]] && [[ "$(wc -l < "${ERRORS}")" -gt 1 ]]; then
  echo "[ERROR] Unresolved manifest rows found: ${ERRORS}" >&2
  exit 4
fi
