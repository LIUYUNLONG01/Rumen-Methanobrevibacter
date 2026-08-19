#!/usr/bin/env bash
set -euo pipefail
BASE_DIR="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
mkdir -p "$BASE_DIR/logs"
nohup bash "$BASE_DIR/scripts/231_run_Figure4_v01.sh" "$BASE_DIR" > "$BASE_DIR/logs/Figure4_v01.log" 2>&1 &
echo $! > "$BASE_DIR/logs/Figure4_v01.pid"
echo "PID $(cat "$BASE_DIR/logs/Figure4_v01.pid")"
