#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
OUT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids/01_prodigal"
EXPECTED=1119

count() {
  find "${OUT}" -maxdepth 1 -type f -name "$1" -size +0c \
    2>/dev/null | wc -l
}

FAA="$(count '*.faa')"
GFF="$(count '*.gff')"
GENES="$(count '*.genes.fna')"
FAILED="$(
  {
    grep -l $'\tFAILED\t' "${OUT}/status"/*.tsv 2>/dev/null || true
  } | wc -l
)"
PCT="$(awk -v n="${FAA}" -v d="${EXPECTED}" 'BEGIN{printf "%.1f",100*n/d}')"

echo "Unique-contig Prodigal progress"
echo "=============================="
echo "Expected : ${EXPECTED}"
echo "FAA      : ${FAA}"
echo "GFF      : ${GFF}"
echo "Genes    : ${GENES}"
echo "Failed   : ${FAILED}"
echo "Progress : ${PCT}%"
