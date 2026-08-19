#!/usr/bin/env bash
#SBATCH --job-name=Mb_Fig5
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=logs/Figure5_%j.out
#SBATCH --error=logs/Figure5_%j.err
set -euo pipefail
PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${FIG5_ENV:-mb_mcr_core}"
bash "$PROJECT_DIR/scripts/243_run_Figure5_v01.sh" "$PROJECT_DIR"
