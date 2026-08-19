#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
OUT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids/03_kofam_search"

for ko in K00399 K00401 K00402 K03421 K03422; do
  status=PENDING
  [[ -s "${OUT}/status/${ko}.tsv" ]] \
    && status="$(awk -F '\t' 'NR==2{print $2}' "${OUT}/status/${ko}.tsv")"
  hits=NA
  [[ -s "${OUT}/${ko}.tblout" ]] \
    && hits="$({ grep -vc '^#' "${OUT}/${ko}.tblout" || true; })"
  printf "%-8s %-20s candidates=%s\n" "${ko}" "${status}" "${hits}"
done
