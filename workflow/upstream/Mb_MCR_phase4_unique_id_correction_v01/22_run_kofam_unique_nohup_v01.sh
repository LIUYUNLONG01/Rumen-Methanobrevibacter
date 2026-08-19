#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
DB_TAG="${3:-kofam_download_20260715}"
MODEL_JOBS="${4:-5}"
CPUS_PER_MODEL="${5:-6}"

PARALLEL="${ENV_PREFIX}/bin/parallel"
WORKER="${ANALYSIS_DIR}/90_scripts/22_kofam_unique_worker_nohup_v01.sh"
ROOT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids"
LOGDIR="${ANALYSIS_DIR}/99_logs/kofam_unique_parallel"
OUT="${ROOT}/03_kofam_search"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
JOBLOG="${LOGDIR}/kofam_unique_${STAMP}.joblog.tsv"
KOS=(K00399 K00401 K00402 K03421 K03422)

mkdir -p "${LOGDIR}" "${OUT}"

set +e
printf "%s\n" "${KOS[@]}" \
  | "${PARALLEL}" \
      --will-cite \
      --jobs "${MODEL_JOBS}" \
      --joblog "${JOBLOG}" \
      --line-buffer \
      "${WORKER}" \
      "${ANALYSIS_DIR}" \
      "${ENV_PREFIX}" \
      "${DB_TAG}" \
      "{}" \
      "${CPUS_PER_MODEL}"
RC=$?
set -e

COMPLETE="$(
  {
    grep -l -E $'\t(COMPLETE|SKIPPED_COMPLETE)\t' \
      "${OUT}/status"/*.tsv 2>/dev/null || true
  } | wc -l
)"
FAILED="$(
  {
    grep -l $'\tFAILED\t' "${OUT}/status"/*.tsv 2>/dev/null || true
  } | wc -l
)"

echo "complete_models=${COMPLETE}"
echo "failed_models=${FAILED}"
echo "parallel_exit_code=${RC}"

[[ "${COMPLETE}" -eq 5 && "${FAILED}" -eq 0 ]] || exit 3
echo "[DONE] All five unique-ID KOfam searches completed."
