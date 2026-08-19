#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
python "$PROJECT_DIR/scripts/240_render_Figure5_real3D_v01.py" --project-dir "$PROJECT_DIR"
python "$PROJECT_DIR/scripts/241_assemble_Figure5_v01.py"
python "$PROJECT_DIR/scripts/242_validate_Figure5_v01.py"
