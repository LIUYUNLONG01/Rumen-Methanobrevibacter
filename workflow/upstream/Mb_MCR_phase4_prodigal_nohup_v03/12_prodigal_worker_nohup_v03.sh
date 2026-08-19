#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:?ANALYSIS_DIR is required}"
ENV_PREFIX="${2:?ENV_PREFIX is required}"
ANALYSIS_ID="${3:?ANALYSIS_ID is required}"
INPUT_FASTA="${4:?INPUT_FASTA is required}"

PRODIGAL_EXE="${ENV_PREFIX}/bin/prodigal"
OUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction/01_prodigal"
STATUS_DIR="${OUT_DIR}/status"
WORKER_LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_workers"
TMP_ROOT="${ANALYSIS_DIR}/05_mcr_extraction/00_tmp/prodigal"

FAA="${OUT_DIR}/${ANALYSIS_ID}.faa"
GENE_FNA="${OUT_DIR}/${ANALYSIS_ID}.genes.fna"
GFF="${OUT_DIR}/${ANALYSIS_ID}.gff"
STATUS="${STATUS_DIR}/${ANALYSIS_ID}.tsv"
WORKER_LOG="${WORKER_LOG_DIR}/${ANALYSIS_ID}.log"

mkdir -p "${OUT_DIR}" "${STATUS_DIR}" "${WORKER_LOG_DIR}" "${TMP_ROOT}"
exec > "${WORKER_LOG}" 2>&1

START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
HOSTNAME_NOW="$(hostname 2>/dev/null || echo unknown)"

write_status() {
  local state="$1"
  local detail="$2"
  local end_utc
  end_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

  {
    echo -e "analysis_id\tstatus\tstart_utc\tend_utc\thostname\tdetail"
    echo -e "${ANALYSIS_ID}\t${state}\t${START_UTC}\t${end_utc}\t${HOSTNAME_NOW}\t${detail}"
  } > "${STATUS}.tmp"
  mv "${STATUS}.tmp" "${STATUS}"
}

on_exit() {
  local rc=$?
  if [[ "${rc}" -ne 0 ]]; then
    write_status "FAILED" "exit_code=${rc};log=${WORKER_LOG}"
  fi
  exit "${rc}"
}
trap on_exit EXIT

echo "[INFO] analysis_id=${ANALYSIS_ID}"
echo "[INFO] input_fasta=${INPUT_FASTA}"
echo "[INFO] prodigal=${PRODIGAL_EXE}"
echo "[INFO] start_utc=${START_UTC}"

[[ -x "${PRODIGAL_EXE}" ]] || {
  echo "[ERROR] Prodigal executable missing: ${PRODIGAL_EXE}" >&2
  exit 2
}
[[ -s "${INPUT_FASTA}" ]] || {
  echo "[ERROR] Input FASTA missing or empty: ${INPUT_FASTA}" >&2
  exit 2
}

if [[ -s "${FAA}" && -s "${GENE_FNA}" && -s "${GFF}" ]]; then
  echo "[INFO] Complete outputs already exist; skipping."
  write_status "SKIPPED_COMPLETE" "existing_outputs"
  trap - EXIT
  exit 0
fi

TMP_DIR="$(mktemp -d "${TMP_ROOT}/${ANALYSIS_ID}.XXXXXX")"
NORMALIZED="${TMP_DIR}/${ANALYSIS_ID}.normalized.fna"
TMP_FAA="${TMP_DIR}/${ANALYSIS_ID}.faa"
TMP_GENE_FNA="${TMP_DIR}/${ANALYSIS_ID}.genes.fna"
TMP_GFF="${TMP_DIR}/${ANALYSIS_ID}.gff"

cleanup() {
  rm -rf "${TMP_DIR}"
}
trap 'cleanup; on_exit' EXIT

awk -v prefix="${ANALYSIS_ID}" '
  /^>/ {
    sub(/^>/, ">" prefix "|")
    print
    next
  }
  { print }
' "${INPUT_FASTA}" > "${NORMALIZED}"

"${PRODIGAL_EXE}" \
  -i "${NORMALIZED}" \
  -a "${TMP_FAA}" \
  -d "${TMP_GENE_FNA}" \
  -o "${TMP_GFF}" \
  -f gff \
  -p meta \
  -g 11 \
  -q

[[ -s "${TMP_FAA}" ]] || {
  echo "[ERROR] Empty protein output." >&2
  exit 3
}
[[ -s "${TMP_GENE_FNA}" ]] || {
  echo "[ERROR] Empty nucleotide CDS output." >&2
  exit 3
}
[[ -s "${TMP_GFF}" ]] || {
  echo "[ERROR] Empty GFF output." >&2
  exit 3
}

mv "${TMP_FAA}" "${FAA}"
mv "${TMP_GENE_FNA}" "${GENE_FNA}"
mv "${TMP_GFF}" "${GFF}"

PROTEIN_COUNT="$(grep -c '^>' "${FAA}" || true)"
CDS_COUNT="$(grep -vc '^#' "${GFF}" || true)"

echo "[INFO] protein_count=${PROTEIN_COUNT}"
echo "[INFO] cds_count=${CDS_COUNT}"
echo "[DONE] ${ANALYSIS_ID}"

write_status \
  "COMPLETE" \
  "proteins=${PROTEIN_COUNT};cds=${CDS_COUNT};faa=${FAA}"

cleanup
trap - EXIT
exit 0
