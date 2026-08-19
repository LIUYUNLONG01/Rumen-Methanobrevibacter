#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CONDA_BIN="${2:-${HOME}/anaconda3/bin/conda}"
ENV_PREFIX="${3:-${HOME}/anaconda3/envs/mb_mcr_pangenome}"

YAML="${ANALYSIS_DIR}/90_scripts/environment_mb_mcr_pangenome_v01.yml"
LOG_DIR="${ANALYSIS_DIR}/99_logs"
VERSION_DIR="${ANALYSIS_DIR}/20_rumen_pangenome/03_environment"

[[ -x "${CONDA_BIN}" ]] || {
  echo "[ERROR] conda not executable: ${CONDA_BIN}" >&2
  exit 2
}

[[ -f "${YAML}" ]] || {
  echo "[ERROR] Environment YAML missing: ${YAML}" >&2
  exit 2
}

mkdir -p \
  "${LOG_DIR}" \
  "${VERSION_DIR}"

if [[ -x "${ENV_PREFIX}/bin/orthofinder" ]]; then
  echo "[INFO] Existing pangenome environment detected:"
  echo "${ENV_PREFIX}"
else
  "${CONDA_BIN}" env create \
    -p "${ENV_PREFIX}" \
    -f "${YAML}"
fi

"${ENV_PREFIX}/bin/python" --version \
  > "${VERSION_DIR}/python_version_v01.txt" \
  2>&1

"${ENV_PREFIX}/bin/orthofinder" --help \
  > "${VERSION_DIR}/orthofinder_help_v01.txt" \
  2>&1 || true

"${ENV_PREFIX}/bin/diamond" version \
  > "${VERSION_DIR}/diamond_version_v01.txt" \
  2>&1

"${ENV_PREFIX}/bin/mmseqs" version \
  > "${VERSION_DIR}/mmseqs_version_v01.txt" \
  2>&1

"${CONDA_BIN}" list \
  -p "${ENV_PREFIX}" \
  > "${VERSION_DIR}/conda_list_mb_mcr_pangenome_v01.tsv"

"${CONDA_BIN}" list \
  -p "${ENV_PREFIX}" \
  --explicit \
  > "${VERSION_DIR}/conda_explicit_mb_mcr_pangenome_v01.txt"

echo "[DONE] Pangenome environment is available:"
echo "${ENV_PREFIX}"
