#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"
MAX_LOCUS_SPAN="${5:-25000}"

"${CORE_ENV}/bin/python" \
  "${ANALYSIS_DIR}/90_scripts/28_curate_mcr_loci_and_mcra.py" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --max-locus-span-bp "${MAX_LOCUS_SPAN}"

"${PHYLO_ENV}/bin/python" \
  "${ANALYSIS_DIR}/90_scripts/29_make_mcra_itol_annotations.py" \
  --analysis-dir "${ANALYSIS_DIR}"

bash "${ANALYSIS_DIR}/90_scripts/30_run_mcra_phylogeny_nohup.sh" \
  "${ANALYSIS_DIR}" \
  "${PHYLO_ENV}" \
  "${THREADS}"

bash "${ANALYSIS_DIR}/90_scripts/31_package_phase5a_results.sh" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 5A completed."
