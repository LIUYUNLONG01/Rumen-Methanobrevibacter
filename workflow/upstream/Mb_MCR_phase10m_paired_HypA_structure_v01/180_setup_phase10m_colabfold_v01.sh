#!/usr/bin/env bash
set -Eeuo pipefail

CONDA_ROOT="${1:-${HOME}/anaconda3}"
ENV_DIR="${2:-${CONDA_ROOT}/envs/mb_mcr_structure}"
MODE="${3:-cuda12}"

CONDA="${CONDA_ROOT}/bin/conda"

[[ -x "${CONDA}" ]] || {
  echo "[ERROR] Conda not found: ${CONDA}" >&2
  exit 2
}

case "${MODE}" in
  cuda12|cuda13|cpu)
    ;;
  *)
    echo "[ERROR] MODE must be cuda12, cuda13 or cpu" >&2
    exit 2
    ;;
esac

if [[ ! -x "${ENV_DIR}/bin/python" ]]; then
  "${CONDA}" create \
    -y \
    -p "${ENV_DIR}" \
    -c conda-forge \
    -c bioconda \
    python=3.13 \
    kalign2=2.04 \
    hhsuite=3.3.0 \
    mmseqs2=18.8cc5c
fi

PIP="${ENV_DIR}/bin/pip"

"${PIP}" install \
  --upgrade \
  pip \
  wheel \
  setuptools

if [[ "${MODE}" == "cuda12" ]]; then
  "${PIP}" install \
    "colabfold[alphafold,openmm]==1.6.2" \
    "jax[cuda12]" \
    "openmm[cuda12]"
elif [[ "${MODE}" == "cuda13" ]]; then
  "${PIP}" install \
    "colabfold[alphafold,openmm]==1.6.2" \
    "jax[cuda13]" \
    "openmm[cuda13]"
else
  "${PIP}" install \
    "colabfold[alphafold,openmm]==1.6.2"
fi

"${ENV_DIR}/bin/colabfold_batch" \
  --help \
  >/dev/null

echo "[DONE] ColabFold environment:"
echo "${ENV_DIR}"
echo "mode=${MODE}"
