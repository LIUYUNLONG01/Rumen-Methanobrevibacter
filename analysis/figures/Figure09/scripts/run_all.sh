#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
PYTHON="${PYTHON:-python3}"

mkdir -p "${PROJECT_DIR}/QA/runtime_home/.cache/fontconfig"
mkdir -p "${PROJECT_DIR}/QA/runtime_cache/fontconfig"
mkdir -p "${PROJECT_DIR}/QA/mplconfig"

HOME="${PROJECT_DIR}/QA/runtime_home" \
XDG_CACHE_HOME="${PROJECT_DIR}/QA/runtime_cache" \
MPLCONFIGDIR="${PROJECT_DIR}/QA/mplconfig" \
"${PYTHON}" "${SCRIPT_DIR}/render_figure9_and_extended_data.py" \
  --project-dir "${PROJECT_DIR}"
