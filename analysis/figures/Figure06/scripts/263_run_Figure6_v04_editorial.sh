#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${SCRIPT_DIR}/../QA/matplotlib_cache}"
mkdir -p "${MPLCONFIGDIR}"

if [[ "${REFRESH_INPUTS:-0}" == "1" ]]; then
  "${PYTHON_BIN}" "${SCRIPT_DIR}/260_prepare_Figure6_v04_editorial_inputs.py"
fi
"${PYTHON_BIN}" "${SCRIPT_DIR}/261_assemble_Figure6_v04_editorial.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/262_package_Figure6_v04_editorial.py"

echo "Figure 6 v04 editorial release completed."
