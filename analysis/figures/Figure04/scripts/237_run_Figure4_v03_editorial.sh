#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NCC_ROOT="$(cd "${ROOT}/../../../.." && pwd)"
PYTHON="${FIGURE4_PYTHON:-${NCC_ROOT}/.conda_envs/docking-md/bin/python}"
PYMOL_BIN="${PYMOL_BIN:-/Applications/PyMOL.app/Contents/bin/pymol}"
export MPLCONFIGDIR="${ROOT}/.mplconfig"
mkdir -p "${MPLCONFIGDIR}"

"${PYTHON}" "${ROOT}/scripts/234_render_Figure4_structures_v03_editorial.py" --project-dir "${ROOT}" --pymol-bin "${PYMOL_BIN}"
"${PYTHON}" "${ROOT}/scripts/235_assemble_Figure4_v03_editorial.py" --project-dir "${ROOT}"
"${PYTHON}" "${ROOT}/scripts/236_package_Figure4_v03_editorial.py" --project-dir "${ROOT}"
