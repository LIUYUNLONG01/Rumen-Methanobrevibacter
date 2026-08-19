#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:?}"
ENV_PREFIX="${2:?}"
DB_TAG="${3:?}"
KO="${4:?}"
CPUS="${5:?}"

ROOT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids"
HMMSEARCH="${ENV_PREFIX}/bin/hmmsearch"
FAA="${ROOT}/02_combined_proteins/all_snapshot_v10_unique_proteins.faa"
HMM="${ANALYSIS_DIR}/00_db/${DB_TAG}/mcr_target_profiles/${KO}.hmm"
OUT="${ROOT}/03_kofam_search"
LOGDIR="${ANALYSIS_DIR}/99_logs/kofam_unique_workers"
STATUSDIR="${OUT}/status"

mkdir -p "${OUT}" "${LOGDIR}" "${STATUSDIR}"
exec > "${LOGDIR}/${KO}.log" 2>&1

TBL="${OUT}/${KO}.tblout"
DOM="${OUT}/${KO}.domtblout"
TXT="${OUT}/${KO}.hmmsearch.txt"
STATUS="${STATUSDIR}/${KO}.tsv"
START="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

write_status() {
  {
    echo -e "ko\tstatus\tstart_utc\tend_utc\tdetail"
    echo -e "${KO}\t$1\t${START}\t$(date -u +%Y-%m-%dT%H:%M:%SZ)\t$2"
  } > "${STATUS}.tmp"
  mv "${STATUS}.tmp" "${STATUS}"
}

on_exit() {
  rc=$?
  [[ "${rc}" -eq 0 ]] || write_status FAILED "exit_code=${rc}"
  exit "${rc}"
}
trap on_exit EXIT

if [[ -s "${TBL}" && -s "${DOM}" && -s "${TXT}" ]]; then
  write_status SKIPPED_COMPLETE existing_outputs
  trap - EXIT
  exit 0
fi

"${HMMSEARCH}" \
  --cpu "${CPUS}" \
  --noali \
  --notextw \
  --tblout "${TBL}.tmp" \
  --domtblout "${DOM}.tmp" \
  "${HMM}" \
  "${FAA}" > "${TXT}.tmp"

mv "${TBL}.tmp" "${TBL}"
mv "${DOM}.tmp" "${DOM}"
mv "${TXT}.tmp" "${TXT}"

CANDIDATES="$({ grep -vc '^#' "${TBL}" || true; })"
write_status COMPLETE "candidate_hits=${CANDIDATES}"
trap - EXIT
