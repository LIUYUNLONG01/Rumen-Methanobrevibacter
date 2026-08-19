#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NCC_ROOT="$(cd "${ROOT}/../../../.." && pwd)"
PYTHON="${FIGURE5_PYTHON:-${NCC_ROOT}/.conda_envs/docking-md/bin/python}"
export MPLCONFIGDIR="${ROOT}/.mplconfig"
mkdir -p "${MPLCONFIGDIR}"

"${PYTHON}" "${ROOT}/scripts/247_render_Figure5_structures_v02_editorial.py" --project-dir "${ROOT}"
"${PYTHON}" "${ROOT}/scripts/248_assemble_Figure5_v02_editorial.py" --project-dir "${ROOT}"
"${PYTHON}" "${ROOT}/scripts/249_package_Figure5_v02_editorial.py" --project-dir "${ROOT}"
