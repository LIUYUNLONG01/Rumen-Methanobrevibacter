#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
ENGINE="${MB_MCR_RENDER_ENGINE:-auto}"

python3 "$SCRIPT_DIR/200_prepare_Figure2_source_data_v02.py" "$BASE_DIR"

case "$ENGINE" in
  R|r)
    command -v Rscript >/dev/null 2>&1 || { echo "ERROR: Rscript not found" >&2; exit 2; }
    Rscript "$SCRIPT_DIR/202_render_Figure2_pangenome_v02.R" "$BASE_DIR"
    ;;
  python|Python|PYTHON)
    python3 "$SCRIPT_DIR/201_render_Figure2_pangenome_reference_v02.py" "$BASE_DIR"
    ;;
  auto)
    if command -v Rscript >/dev/null 2>&1; then
      Rscript "$SCRIPT_DIR/202_render_Figure2_pangenome_v02.R" "$BASE_DIR"
    else
      echo "Rscript not found; using the tested Python reference renderer." >&2
      python3 "$SCRIPT_DIR/201_render_Figure2_pangenome_reference_v02.py" "$BASE_DIR"
    fi
    ;;
  *)
    echo "ERROR: MB_MCR_RENDER_ENGINE must be auto, R, or python" >&2
    exit 2
    ;;
esac

python3 "$SCRIPT_DIR/203_validate_Figure2_v02.py" "$BASE_DIR"
echo "Figure 2 v02 completed: $BASE_DIR/outputs"
