#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:?ANALYSIS_DIR required}"
ENV_PREFIX="${2:?ENV_PREFIX required}"
ANALYSIS_ID="${3:?ANALYSIS_ID required}"
INPUT_FASTA="${4:?INPUT_FASTA required}"

PYTHON="${ENV_PREFIX}/bin/python"
PRODIGAL="${ENV_PREFIX}/bin/prodigal"
NORMALIZER="${ANALYSIS_DIR}/90_scripts/20_normalize_fasta_unique_contigs.py"

ROOT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids"
OUT_DIR="${ROOT}/01_prodigal"
MAP_DIR="${ROOT}/01_prodigal_contig_maps"
TMP_ROOT="${ROOT}/00_tmp"
STATUS_DIR="${OUT_DIR}/status"
LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_unique_workers"

FAA="${OUT_DIR}/${ANALYSIS_ID}.faa"
GENES="${OUT_DIR}/${ANALYSIS_ID}.genes.fna"
GFF="${OUT_DIR}/${ANALYSIS_ID}.gff"
MAP_GZ="${MAP_DIR}/${ANALYSIS_ID}.contig_map.tsv.gz"
STATUS="${STATUS_DIR}/${ANALYSIS_ID}.tsv"
LOG="${LOG_DIR}/${ANALYSIS_ID}.log"

mkdir -p \
  "${OUT_DIR}" "${MAP_DIR}" "${TMP_ROOT}" \
  "${STATUS_DIR}" "${LOG_DIR}"
exec > "${LOG}" 2>&1

START="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

write_status() {
  local state="$1"
  local detail="$2"
  {
    echo -e "analysis_id\tstatus\tstart_utc\tend_utc\tdetail"
    echo -e "${ANALYSIS_ID}\t${state}\t${START}\t$(date -u +%Y-%m-%dT%H:%M:%SZ)\t${detail}"
  } > "${STATUS}.tmp"
  mv "${STATUS}.tmp" "${STATUS}"
}

on_exit() {
  local rc=$?
  if [[ "${rc}" -ne 0 ]]; then
    write_status "FAILED" "exit_code=${rc};log=${LOG}"
  fi
  exit "${rc}"
}
trap on_exit EXIT

[[ -x "${PYTHON}" ]] || exit 2
[[ -x "${PRODIGAL}" ]] || exit 2
[[ -f "${NORMALIZER}" ]] || exit 2
[[ -s "${INPUT_FASTA}" ]] || exit 2

if [[ -s "${FAA}" && -s "${GENES}" && -s "${GFF}" && -s "${MAP_GZ}" ]]; then
  write_status "SKIPPED_COMPLETE" "existing_outputs"
  trap - EXIT
  exit 0
fi

TMP_DIR="$(mktemp -d "${TMP_ROOT}/${ANALYSIS_ID}.XXXXXX")"
NORMALIZED="${TMP_DIR}/${ANALYSIS_ID}.normalized.fna"
MAP="${TMP_DIR}/${ANALYSIS_ID}.contig_map.tsv"
TMP_FAA="${TMP_DIR}/${ANALYSIS_ID}.faa"
TMP_GENES="${TMP_DIR}/${ANALYSIS_ID}.genes.fna"
TMP_GFF="${TMP_DIR}/${ANALYSIS_ID}.gff"
TMP_MAP_GZ="${TMP_DIR}/${ANALYSIS_ID}.contig_map.tsv.gz"

cleanup() {
  rm -rf "${TMP_DIR}"
}
trap 'cleanup; on_exit' EXIT

"${PYTHON}" "${NORMALIZER}" \
  --input-fasta "${INPUT_FASTA}" \
  --analysis-id "${ANALYSIS_ID}" \
  --output-fasta "${NORMALIZED}" \
  --output-map "${MAP}"

"${PRODIGAL}" \
  -i "${NORMALIZED}" \
  -a "${TMP_FAA}" \
  -d "${TMP_GENES}" \
  -o "${TMP_GFF}" \
  -f gff \
  -p meta \
  -g 11 \
  -q

[[ -s "${TMP_FAA}" ]] || exit 3
[[ -s "${TMP_GENES}" ]] || exit 3
[[ -s "${TMP_GFF}" ]] || exit 3
[[ -s "${MAP}" ]] || exit 3

gzip -c "${MAP}" > "${TMP_MAP_GZ}"
[[ -s "${TMP_MAP_GZ}" ]] || exit 3

mv "${TMP_FAA}" "${FAA}"
mv "${TMP_GENES}" "${GENES}"
mv "${TMP_GFF}" "${GFF}"
mv "${TMP_MAP_GZ}" "${MAP_GZ}"

PROTEINS="$(grep -c '^>' "${FAA}" || true)"
CONTIGS="$(gzip -cd "${MAP_GZ}" | awk 'END{print NR-1}')"

write_status \
  "COMPLETE" \
  "proteins=${PROTEINS};contigs=${CONTIGS};faa=${FAA}"

cleanup
trap - EXIT
