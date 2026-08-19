#!/bin/bash
#SBATCH --job-name=mbmcr_g2qm_2pose
#SBATCH --partition=NV_4090D
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-35%6
#SBATCH --output=logs/dual_pose_GAFF2_QMfit.%A_%a.out
#SBATCH --error=logs/dual_pose_GAFF2_QMfit.%A_%a.err

set -euo pipefail

ROOT=${MBMCR_PROJECT_ROOT:?Set MBMCR_PROJECT_ROOT to the formal MD project root}
PREFLIGHT=${ROOT}/06_MD_refinement/dual_F430_pose_family_formal_production_GAFF2_QMfit_preflight_v02.json
MANIFEST=${ROOT}/06_MD_refinement/source_data/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv
RUNNER=${ROOT}/scripts/run_dual_pose_formal_production_GAFF2_v02.py
ENV_BIN=${MBMCR_ENV_BIN:?Set MBMCR_ENV_BIN to the audited OpenMM environment bin directory}
TARGET_NS=${TARGET_NS:-100}

if [[ -z "${ENV_BIN}" || ! -x "${ENV_BIN}/python" ]]; then
  echo "BLOCKED: FORMAL_ENV_BIN must point to the audited formal-production environment" >&2
  exit 64
fi

"${ENV_BIN}/python" - "${PREFLIGHT}" <<'PY'
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
if not path.exists():
    raise SystemExit("BLOCKED: formal preflight JSON is missing")
decision = json.loads(path.read_text(encoding="utf-8")).get("decision")
if decision != "GO":
    raise SystemExit(f"BLOCKED: formal preflight decision is {decision!r}, expected 'GO'")
PY

if [[ ! -s "${MANIFEST}" || ! -s "${RUNNER}" ]]; then
  echo "BLOCKED: formal manifest or reviewed runner is missing" >&2
  exit 65
fi

RUN_ID=$(awk -F '\t' -v row="$((SLURM_ARRAY_TASK_ID + 2))" 'NR == row {print $2}' "${MANIFEST}")
if [[ -z "${RUN_ID}" ]]; then
  echo "BLOCKED: no run_id for array index ${SLURM_ARRAY_TASK_ID}" >&2
  exit 66
fi

mkdir -p "${ROOT}/logs"
export OPENMM_CPU_THREADS="${SLURM_CPUS_PER_TASK}"
export PYTHONNOUSERSITE=1
export PATH="${ENV_BIN}:${PATH}"

exec "${ENV_BIN}/python" "${RUNNER}" \
  --mode production \
  --run-id "${RUN_ID}" \
  --manifest "${MANIFEST}" \
  --target-ns "${TARGET_NS}" \
  --platform CUDA \
  --device-index 0 \
  --precision mixed \
  --output-root "${ROOT}/06_MD_refinement/formal_production_GAFF2_QMfit_v02/results"
