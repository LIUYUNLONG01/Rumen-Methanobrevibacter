#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase5a_mcra_phylogeny_${STAMP}.tar.gz"

tar -czf "${OUT}" -C "${ANALYSIS_DIR}" \
  "06_mcra_phylogeny/01_curated_inputs" \
  "06_mcra_phylogeny/02_tree" \
  "06_mcra_phylogeny/03_itol"

echo "${OUT}"
