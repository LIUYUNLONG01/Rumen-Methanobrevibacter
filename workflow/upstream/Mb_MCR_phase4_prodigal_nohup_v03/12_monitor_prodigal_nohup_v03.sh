#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"

OUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction/01_prodigal"
STATUS_DIR="${OUT_DIR}/status"
WORKER_LOG_DIR="${ANALYSIS_DIR}/99_logs/prodigal_workers"
MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"

EXPECTED=1119
if [[ -f "${MANIFEST}" ]]; then
  EXPECTED="$(( $(wc -l < "${MANIFEST}") - 1 ))"
fi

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
COMPLETE_COUNT="$(
  grep -l $'\tCOMPLETE\t\|\tSKIPPED_COMPLETE\t' \
    "${STATUS_DIR}"/*.tsv 2>/dev/null | wc -l
)"
FAILED_COUNT="$(
  grep -l $'\tFAILED\t' "${STATUS_DIR}"/*.tsv 2>/dev/null | wc -l
)"

PERCENT="$(
  awk -v done="${FAA_COUNT}" -v total="${EXPECTED}" \
    'BEGIN { if (total > 0) printf "%.1f", 100 * done / total; else print "0.0" }'
)"

echo "Prodigal nohup progress"
echo "======================"
echo "Expected genomes : ${EXPECTED}"
echo "FAA complete     : ${FAA_COUNT}"
echo "GFF complete     : ${GFF_COUNT}"
echo "Gene FNA complete: ${GENE_FNA_COUNT}"
echo "Status complete  : ${COMPLETE_COUNT}"
echo "Status failed    : ${FAILED_COUNT}"
echo "Progress         : ${PERCENT}%"
echo

if [[ "${FAILED_COUNT}" -gt 0 ]]; then
  echo "Failed genomes:"
  grep -l $'\tFAILED\t' "${STATUS_DIR}"/*.tsv 2>/dev/null \
    | sed 's#.*/##; s/\.tsv$//' \
    | head -n 30
fi

echo
echo "Most recent worker logs:"
find "${WORKER_LOG_DIR}" -maxdepth 1 -type f -name '*.log' \
  -printf '%T@ %p\n' 2>/dev/null \
  | sort -nr \
  | head -n 5 \
  | cut -d' ' -f2-
