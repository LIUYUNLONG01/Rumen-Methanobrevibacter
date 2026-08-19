#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CONDA_BIN="${2:-${HOME}/anaconda3/bin/conda}"
ENV_PREFIX="${3:-${HOME}/anaconda3/envs/mb_mcr_annotation}"

YAML="${ANALYSIS_DIR}/90_scripts/environment_mb_mcr_annotation_v01.yml"
VERSION_DIR="${ANALYSIS_DIR}/20_rumen_pangenome/08_candidate_functional_annotation/00_environment"

[[ -x "${CONDA_BIN}" ]] || {
  echo "[ERROR] conda is not executable: ${CONDA_BIN}" >&2
  exit 2
}

[[ -f "${YAML}" ]] || {
  echo "[ERROR] Environment YAML missing: ${YAML}" >&2
  exit 2
}

mkdir -p "${VERSION_DIR}"

if [[ -x "${ENV_PREFIX}/bin/exec_annotation" ]]; then
  echo "[INFO] Existing annotation environment detected:"
  echo "${ENV_PREFIX}"
else
  "${CONDA_BIN}" env create \
    -p "${ENV_PREFIX}" \
    -f "${YAML}"
fi

"${CONDA_BIN}" list \
  -p "${ENV_PREFIX}" \
  > "${VERSION_DIR}/conda_list_mb_mcr_annotation_v01.tsv"

"${CONDA_BIN}" list \
  -p "${ENV_PREFIX}" \
  --explicit \
  > "${VERSION_DIR}/conda_explicit_mb_mcr_annotation_v01.txt"

bash \
  "${ANALYSIS_DIR}/90_scripts/144_check_mb_mcr_annotation_env_v01.sh" \
  "${ENV_PREFIX}"

echo "[DONE] Candidate-annotation environment is available:"
echo "${ENV_PREFIX}"
