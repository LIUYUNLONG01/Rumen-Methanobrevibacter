#!/bin/bash
#SBATCH --job-name=mbmcr_200ns
#SBATCH --partition=NV_4090D
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --exclude=gpu04
#SBATCH --mem=48G
#SBATCH --time=3-00:00:00
#SBATCH --array=0-35%20
#SBATCH --output=logs/production.%A_%a.out
#SBATCH --error=logs/production.%A_%a.err

set -euo pipefail

ROOT=${MBMCR_PROJECT_ROOT:?Set MBMCR_PROJECT_ROOT to the formal MD project root}
MD=${ROOT}/06_MD_refinement
EXT=${MD}/200ns_extension_v01
ENV_BIN=${MBMCR_ENV_BIN:?Set MBMCR_ENV_BIN to the audited OpenMM environment bin directory}
ORIGINAL_MANIFEST=${MD}/source_data/MD_dual_pose_formal_production_GAFF2_QMfit_manifest_v02.tsv
CORRECTED_ROOT=${MD}/REP04_table11_correction_v01
CORRECTED_MANIFEST=${CORRECTED_ROOT}/source_data/REP04_table11_formal_manifest_v01.tsv
READINESS=${EXT}/extension_readiness_audit_v01.json
RESUME_WRAPPER=${EXT}/run_200ns_extension_resume_safe_v01.py
TARGET_NS=${TARGET_NS:-200}

if [[ ! -x "${ENV_BIN}/python" ]]; then
  echo "BLOCKED: audited OpenMM environment is unavailable" >&2
  exit 64
fi
if [[ ! -s "${READINESS}" ]] || ! grep -q '"decision": "GO"' "${READINESS}"; then
  echo "BLOCKED: 200 ns extension readiness audit is absent or not GO" >&2
  exit 65
fi
if [[ ! -s "${RESUME_WRAPPER}" ]]; then
  echo "BLOCKED: resume-safe topology wrapper is unavailable" >&2
  exit 66
fi

if (( SLURM_ARRAY_TASK_ID >= 18 && SLURM_ARRAY_TASK_ID <= 23 )); then
  MANIFEST=${CORRECTED_MANIFEST}
  RUNNER_KIND=corrected_REP04
  OUTPUT_ROOT=${CORRECTED_ROOT}/results/formal_production_100ns_v01
  SOURCE_CLASS=CORRECTED_REP04_TABLE11
else
  MANIFEST=${ORIGINAL_MANIFEST}
  RUNNER_KIND=original
  OUTPUT_ROOT=${MD}/formal_production_GAFF2_QMfit_v02/results
  SOURCE_CLASS=ORIGINAL_VALID_RECEPTOR
fi

if [[ ! -s "${MANIFEST}" ]]; then
  echo "BLOCKED: selected manifest is unavailable" >&2
  exit 67
fi

RUN_ID=$(awk -F '\t' -v idx="${SLURM_ARRAY_TASK_ID}" 'NR > 1 && $1 == idx {print $2}' "${MANIFEST}")
if [[ -z "${RUN_ID}" ]]; then
  echo "BLOCKED: no run identity for array index ${SLURM_ARRAY_TASK_ID}" >&2
  exit 68
fi

echo "array_index=${SLURM_ARRAY_TASK_ID} run_id=${RUN_ID} source=${SOURCE_CLASS} target_ns=${TARGET_NS}"
export PYTHONNOUSERSITE=1
export OPENMM_CPU_THREADS=${SLURM_CPUS_PER_TASK}
export PATH=${ENV_BIN}:${PATH}

exec "${ENV_BIN}/python" "${RESUME_WRAPPER}" \
  --runner-kind "${RUNNER_KIND}" \
  --mode production \
  --run-id "${RUN_ID}" \
  --manifest "${MANIFEST}" \
  --target-ns "${TARGET_NS}" \
  --platform CUDA \
  --device-index 0 \
  --precision mixed \
  --output-root "${OUTPUT_ROOT}"
