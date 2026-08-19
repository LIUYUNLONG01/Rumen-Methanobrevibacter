#!/usr/bin/env bash
set -Eeuo pipefail

CONDA_EXE="${1:-${HOME}/anaconda3/bin/conda}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
YML="${SCRIPT_DIR}/environment_mcr_phylo.yml"

[[ -x "${CONDA_EXE}" ]] || {
  echo "[ERROR] Conda not found: ${CONDA_EXE}" >&2
  exit 2
}
[[ -f "${YML}" ]] || {
  echo "[ERROR] YAML not found: ${YML}" >&2
  exit 2
}

if [[ -x "${ENV_PREFIX}/bin/python" ]]; then
  echo "[INFO] Reusing environment: ${ENV_PREFIX}"
else
  "${CONDA_EXE}" env create \
    --prefix "${ENV_PREFIX}" \
    --file "${YML}"
fi

"${ENV_PREFIX}/bin/python" --version
"${ENV_PREFIX}/bin/mafft" --version 2>&1 | head -n 1 || true
"${ENV_PREFIX}/bin/clipkit" --version || true

if [[ -x "${ENV_PREFIX}/bin/iqtree2" ]]; then
  "${ENV_PREFIX}/bin/iqtree2" -version | head -n 2
elif [[ -x "${ENV_PREFIX}/bin/iqtree" ]]; then
  "${ENV_PREFIX}/bin/iqtree" -version | head -n 2
else
  echo "[ERROR] IQ-TREE not found in ${ENV_PREFIX}" >&2
  exit 3
fi

echo "[DONE] Phylogeny environment ready: ${ENV_PREFIX}"
