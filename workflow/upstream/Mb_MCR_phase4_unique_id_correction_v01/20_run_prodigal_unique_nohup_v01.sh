#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
JOBS="${3:-16}"

PARALLEL="${ENV_PREFIX}/bin/parallel"
WORKER="${ANALYSIS_DIR}/90_scripts/20_prodigal_unique_worker_nohup_v01.sh"
MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"
ROOT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids"
TASK_DIR="${ROOT}/00_tasklists"
TASKS="${TASK_DIR}/prodigal_unique_tasks.tsv"
LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_unique_parallel"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
JOBLOG="${LOG_DIR}/prodigal_unique_${STAMP}.joblog.tsv"

[[ -x "${PARALLEL}" ]] || exit 2
[[ -x "${WORKER}" ]] || exit 2
[[ -f "${MANIFEST}" ]] || exit 2

mkdir -p "${TASK_DIR}" "${LOG_DIR}"

awk -F '\t' '
  NR==1 {
    for(i=1;i<=NF;i++) h[$i]=i
    next
  }
  {
    print $h["analysis_id"] "\t" $h["analysis_symlink_fasta"]
  }
' "${MANIFEST}" > "${TASKS}"

EXPECTED="$(wc -l < "${TASKS}")"
[[ "${EXPECTED}" -eq 1119 ]] || {
  echo "[ERROR] Expected 1119 tasks; observed ${EXPECTED}" >&2
  exit 3
}

set +e
"${PARALLEL}" \
  --will-cite \
  --jobs "${JOBS}" \
  --colsep '\t' \
  --joblog "${JOBLOG}" \
  --line-buffer \
  "${WORKER}" \
  "${ANALYSIS_DIR}" \
  "${ENV_PREFIX}" \
  "{1}" \
  "{2}" \
  :::: "${TASKS}"
PARALLEL_RC=$?
set -e

OUT_DIR="${ROOT}/01_prodigal"
FAILED="$(
  {
    grep -l $'\tFAILED\t' "${OUT_DIR}/status"/*.tsv 2>/dev/null || true
  } | wc -l
)"
FAA="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.faa' -size +0c | wc -l
)"
GFF="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.gff' -size +0c | wc -l
)"
GENES="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.genes.fna' -size +0c | wc -l
)"

echo "expected=${EXPECTED}"
echo "faa=${FAA}"
echo "gff=${GFF}"
echo "genes=${GENES}"
echo "failed=${FAILED}"
echo "parallel_exit_code=${PARALLEL_RC}"

if [[ "${FAA}" -eq "${EXPECTED}" \
   && "${GFF}" -eq "${EXPECTED}" \
   && "${GENES}" -eq "${EXPECTED}" \
   && "${FAILED}" -eq 0 ]]; then
  echo "[DONE] Unique-contig Prodigal completed for all genomes."
  exit 0
fi

echo "[ERROR] Incomplete; rerun the same command." >&2
exit 3
