#!/usr/bin/env bash
set -euo pipefail
BASE_DIR="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
python "$BASE_DIR/scripts/230_rebuild_Figure4_v01.py"
