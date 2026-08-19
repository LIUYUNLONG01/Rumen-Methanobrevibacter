#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase5c_robust_derep_McrABG_${STAMP}.tar.gz"

tar -czf "${OUT}" -C "${ANALYSIS_DIR}" \
  "07_ani_dereplication/04_representative_centered_clusters" \
  "06_mcrabg_phylogeny/01_inputs" \
  "06_mcrabg_phylogeny/02_tree" \
  "06_mcrabg_phylogeny/03_reference_annotation"

echo "${OUT}"
