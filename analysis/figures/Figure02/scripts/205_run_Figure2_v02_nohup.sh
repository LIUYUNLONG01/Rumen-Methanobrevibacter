#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
mkdir -p "$BASE_DIR/logs"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
LOG="$BASE_DIR/logs/Figure2_v02_${STAMP}.log"
PIDFILE="$BASE_DIR/logs/Figure2_v02_${STAMP}.pid"
nohup bash "$SCRIPT_DIR/204_run_Figure2_v02.sh" >"$LOG" 2>&1 &
PID=$!
echo "$PID" > "$PIDFILE"
echo "Started Figure 2 v02: PID=$PID"
echo "Log: $LOG"
echo "PID file: $PIDFILE"
