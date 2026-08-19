#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
JOBS="${3:-16}"

PYTHON_EXE="${ENV_PREFIX}/bin/python"
PARALLEL_EXE="${ENV_PREFIX}/bin/parallel"
WORKER="${ANALYSIS_DIR}/90_scripts/12_prodigal_worker_nohup_v03.sh"

MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"
TASK_DIR="${ANALYSIS_DIR}/05_mcr_extraction/00_tasklists"
TASK_LIST="${TASK_DIR}/prodigal_tasks_v03.tsv"
RUN_LOG_DIR="${ANALYSIS_DIR}/99_logs"
PARALLEL_LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_parallel"
SUMMARY_DIR="${ANALYSIS_DIR}/05_mcr_extraction/02_combined_proteins"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
JOBLOG="${PARALLEL_LOG_DIR}/prodigal_parallel_${STAMP}.joblog.tsv"
FAILED_LIST="${PARALLEL_LOG_DIR}/prodigal_failed_${STAMP}.tsv"

[[ -x "${PYTHON_EXE}" ]] || {
  echo "[ERROR] Python missing: ${PYTHON_EXE}" >&2
  exit 2
}
[[ -x "${PARALLEL_EXE}" ]] || {
  echo "[ERROR] GNU parallel missing: ${PARALLEL_EXE}" >&2
  exit 2
}
[[ -x "${ENV_PREFIX}/bin/prodigal" ]] || {
  echo "[ERROR] Prodigal missing: ${ENV_PREFIX}/bin/prodigal" >&2
  exit 2
}
[[ -x "${WORKER}" ]] || {
  echo "[ERROR] Worker script missing or not executable: ${WORKER}" >&2
  exit 2
}
[[ -f "${MANIFEST}" ]] || {
  echo "[ERROR] Manifest missing: ${MANIFEST}" >&2
  exit 2
}
[[ "${JOBS}" =~ ^[0-9]+$ ]] && [[ "${JOBS}" -ge 1 ]] || {
  echo "[ERROR] JOBS must be a positive integer: ${JOBS}" >&2
  exit 2
}

mkdir -p \
  "${TASK_DIR}" \
  "${RUN_LOG_DIR}" \
  "${PARALLEL_LOG_DIR}" \
  "${SUMMARY_DIR}"

AVAILABLE_CPUS="$(nproc 2>/dev/null || echo 1)"
if [[ "${JOBS}" -gt "${AVAILABLE_CPUS}" ]]; then
  echo "[WARNING] Requested jobs (${JOBS}) exceed visible CPUs (${AVAILABLE_CPUS})."
fi

"${PYTHON_EXE}" - "${MANIFEST}" "${TASK_LIST}" <<'PY'
from __future__ import annotations

import csv
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
task_list = Path(sys.argv[2])

rows = []
with manifest.open("r", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    required = {"analysis_id", "analysis_symlink_fasta"}
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise SystemExit(f"Manifest missing columns: {sorted(missing)}")

    for row in reader:
        analysis_id = row["analysis_id"].strip()
        fasta = row["analysis_symlink_fasta"].strip()
        if not analysis_id or not fasta:
            raise SystemExit(f"Empty analysis_id or FASTA path: {row}")
        rows.append((analysis_id, fasta))

if len(rows) != 1119:
    raise SystemExit(f"Expected 1119 tasks, observed {len(rows)}")

if len({row[0] for row in rows}) != len(rows):
    raise SystemExit("Duplicate analysis_id values in manifest")

with task_list.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerows(rows)

print(f"Created {task_list} with {len(rows)} tasks")
PY

EXPECTED="$(wc -l < "${TASK_LIST}")"

echo "[INFO] analysis_dir=${ANALYSIS_DIR}"
echo "[INFO] environment=${ENV_PREFIX}"
echo "[INFO] task_count=${EXPECTED}"
echo "[INFO] parallel_jobs=${JOBS}"
echo "[INFO] visible_cpus=${AVAILABLE_CPUS}"
echo "[INFO] joblog=${JOBLOG}"
echo "[INFO] start_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"

set +e
"${PARALLEL_EXE}" \
  --jobs "${JOBS}" \
  --colsep '\t' \
  --joblog "${JOBLOG}" \
  --line-buffer \
  "${WORKER}" \
  "${ANALYSIS_DIR}" \
  "${ENV_PREFIX}" \
  "{1}" \
  "{2}" \
  :::: "${TASK_LIST}"
PARALLEL_RC=$?
set -e

OUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction/01_prodigal"
STATUS_DIR="${OUT_DIR}/status"

FAA_COUNT="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.faa' -size +0c 2>/dev/null \
    | wc -l
)"
GFF_COUNT="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.gff' -size +0c 2>/dev/null \
    | wc -l
)"
GENE_FNA_COUNT="$(
  find "${OUT_DIR}" -maxdepth 1 -type f -name '*.genes.fna' -size +0c 2>/dev/null \
    | wc -l
)"
STATUS_COUNT="$(
  find "${STATUS_DIR}" -maxdepth 1 -type f -name '*.tsv' -size +0c 2>/dev/null \
    | wc -l
)"
FAILED_STATUS_COUNT="$(
  grep -l $'\tFAILED\t' "${STATUS_DIR}"/*.tsv 2>/dev/null \
    | wc -l
)"

awk -F '\t' '
  NR == 1 { next }
  $7 != 0 { print }
' "${JOBLOG}" > "${FAILED_LIST}" || true

FAILED_JOBLOG_COUNT="$(wc -l < "${FAILED_LIST}")"

SUMMARY="${SUMMARY_DIR}/prodigal_nohup_run_summary_${STAMP}.tsv"
{
  echo -e "metric\tvalue"
  echo -e "expected_genomes\t${EXPECTED}"
  echo -e "parallel_jobs\t${JOBS}"
  echo -e "parallel_exit_code\t${PARALLEL_RC}"
  echo -e "faa_files\t${FAA_COUNT}"
  echo -e "gff_files\t${GFF_COUNT}"
  echo -e "gene_fna_files\t${GENE_FNA_COUNT}"
  echo -e "status_files\t${STATUS_COUNT}"
  echo -e "failed_status_files\t${FAILED_STATUS_COUNT}"
  echo -e "failed_parallel_jobs\t${FAILED_JOBLOG_COUNT}"
  echo -e "joblog\t${JOBLOG}"
  echo -e "failed_list\t${FAILED_LIST}"
  echo -e "end_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${SUMMARY}"

echo
echo "=== PRODIGAL NOHUP SUMMARY ==="
column -t -s $'\t' "${SUMMARY}"

if [[ "${FAA_COUNT}" -ne "${EXPECTED}" \
   || "${GFF_COUNT}" -ne "${EXPECTED}" \
   || "${GENE_FNA_COUNT}" -ne "${EXPECTED}" \
   || "${FAILED_STATUS_COUNT}" -ne 0 ]]; then
  echo "[ERROR] Prodigal run is incomplete."
  echo "[INFO] Rerun the same command; completed genomes will be skipped."
  exit 3
fi

echo "[DONE] All ${EXPECTED} genomes completed successfully."
