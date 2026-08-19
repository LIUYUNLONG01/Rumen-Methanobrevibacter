#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
NCC_DIR="$(cd "${PROJECT_DIR}/../../../.." && pwd)"
DEFAULT_ENV_PYTHON="${NCC_DIR}/.conda_envs/docking-md/bin/python"
if [[ -z "${PYTHON_BIN:-}" && -x "${DEFAULT_ENV_PYTHON}" ]]; then
  PYTHON_BIN="${DEFAULT_ENV_PYTHON}"
else
  PYTHON_BIN="${PYTHON_BIN:-python3}"
fi
export MPLCONFIGDIR="${MPLCONFIGDIR:-${PROJECT_DIR}/.mplconfig}"
mkdir -p "${MPLCONFIGDIR}"
"${PYTHON_BIN}" "${PROJECT_DIR}/scripts/314_prepare_Figure3_source_data_v02.py" --project-dir "${PROJECT_DIR}"
"${PYTHON_BIN}" "${PROJECT_DIR}/scripts/315_render_Figure3_HypA_recruitment_v02.py" --project-dir "${PROJECT_DIR}"
"${PYTHON_BIN}" "${PROJECT_DIR}/scripts/316_validate_Figure3_v02.py" --project-dir "${PROJECT_DIR}"
echo "Figure 3 v02 completed: ${PROJECT_DIR}/outputs"
