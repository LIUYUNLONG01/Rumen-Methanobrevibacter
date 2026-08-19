#!/usr/bin/env bash
set -Eeuo pipefail

CONDA_EXE="${1:-${HOME}/anaconda3/bin/conda}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_quality}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YML="${SCRIPT_DIR}/environment_mcr_quality.yml"

[[ -x "${CONDA_EXE}" ]] || {
  echo "[ERROR] Conda not found: ${CONDA_EXE}" >&2
  exit 2
}
[[ -f "${YML}" ]] || {
  echo "[ERROR] Environment YAML not found: ${YML}" >&2
  exit 2
}

if [[ -x "${ENV_PREFIX}/bin/checkm2" && -x "${ENV_PREFIX}/bin/python" ]]; then
  echo "[INFO] Reusing environment: ${ENV_PREFIX}"
else
  "${CONDA_EXE}" env create \
    --prefix "${ENV_PREFIX}" \
    --file "${YML}"
fi

"${ENV_PREFIX}/bin/python" --version
"${ENV_PREFIX}/bin/checkm2" --version || true
"${ENV_PREFIX}/bin/seqkit" version || true

echo "[DONE] Quality environment ready: ${ENV_PREFIX}"
