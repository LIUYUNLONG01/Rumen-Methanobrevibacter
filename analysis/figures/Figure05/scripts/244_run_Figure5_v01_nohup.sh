#!/usr/bin/env bash
set -euo pipefail
PROJECT_DIR="${1:-$(cd "$(dirname "$0")/.." && pwd)}"
mkdir -p "$PROJECT_DIR/logs"
nohup bash "$PROJECT_DIR/scripts/243_run_Figure5_v01.sh" "$PROJECT_DIR" > "$PROJECT_DIR/logs/Figure5_v01.log" 2>&1 &
echo $! > "$PROJECT_DIR/logs/Figure5_v01.pid"
echo "PID $(cat "$PROJECT_DIR/logs/Figure5_v01.pid")"
