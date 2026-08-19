#!/usr/bin/env bash
#SBATCH --job-name=Mb_Fig4
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/Figure4_v01_%j.out
#SBATCH --error=logs/Figure4_v01_%j.err
set -euo pipefail
BASE_DIR="${PROJECT_DIR:?export PROJECT_DIR=/path/to/Mb_MCR_Figure4_HypA_structure_divergence_v01}"
mkdir -p "$BASE_DIR/logs"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "${FIG4_ENV:-mb_mcr_core}"
python "$BASE_DIR/scripts/230_rebuild_Figure4_v01.py"
