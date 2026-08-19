#!/usr/bin/env bash
#SBATCH --job-name=Mb_Fig2_v02
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=logs/Figure2_v02_%j.out
#SBATCH --error=logs/Figure2_v02_%j.err
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
mkdir -p "$BASE_DIR/logs"
cd "$BASE_DIR"
bash "$SCRIPT_DIR/204_run_Figure2_v02.sh"
