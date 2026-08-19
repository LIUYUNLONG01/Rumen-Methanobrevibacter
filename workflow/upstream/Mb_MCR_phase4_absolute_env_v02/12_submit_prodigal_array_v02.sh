#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
MAX_CONCURRENT="${3:-80}"

MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"
SBATCH_SCRIPT="${ANALYSIS_DIR}/90_scripts/12_prodigal_array_v02.sbatch"
LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_array"

[[ -f "${MANIFEST}" ]] || {
  echo "[ERROR] Manifest missing: ${MANIFEST}" >&2
  exit 2
}
[[ -f "${SBATCH_SCRIPT}" ]] || {
  echo "[ERROR] SBATCH script missing: ${SBATCH_SCRIPT}" >&2
  exit 2
}
[[ -x "${ENV_PREFIX}/bin/prodigal" ]] || {
  echo "[ERROR] Prodigal missing: ${ENV_PREFIX}/bin/prodigal" >&2
  exit 2
}

N="$(( $(wc -l < "${MANIFEST}") - 1 ))"
[[ "${N}" -eq 1119 ]] || {
  echo "[ERROR] Expected 1119 manifest rows; observed ${N}" >&2
  exit 3
}

mkdir -p "${LOG_DIR}"

SUBMISSION="$(
  sbatch \
    --array="1-${N}%${MAX_CONCURRENT}" \
    --chdir="${LOG_DIR}" \
    --export=ALL,ANALYSIS_DIR="${ANALYSIS_DIR}",ENV_PREFIX="${ENV_PREFIX}" \
    "${SBATCH_SCRIPT}"
)"

echo "${SUBMISSION}"
JOB_ID="$(awk '{print $NF}' <<< "${SUBMISSION}")"

{
  echo -e "field\tvalue"
  echo -e "job_id\t${JOB_ID}"
  echo -e "array_size\t${N}"
  echo -e "max_concurrent\t${MAX_CONCURRENT}"
  echo -e "analysis_dir\t${ANALYSIS_DIR}"
  echo -e "environment_prefix\t${ENV_PREFIX}"
  echo -e "submission_time_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${LOG_DIR}/submission_${JOB_ID}.tsv"

echo "[DONE] Submitted Slurm array job ${JOB_ID}."
