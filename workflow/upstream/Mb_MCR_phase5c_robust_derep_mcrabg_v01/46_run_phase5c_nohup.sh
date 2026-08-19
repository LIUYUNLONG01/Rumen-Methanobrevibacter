#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANI_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_ani}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"

"${ANI_ENV}/bin/python" \
  "${ANALYSIS_DIR}/90_scripts/40_build_representative_centered_ani_clusters.py" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --primary-ani 99 \
  --primary-af 50

"${PHYLO_ENV}/bin/python" \
  "${ANALYSIS_DIR}/90_scripts/41_prepare_mcrabg_locus_haplotypes.py" \
  --analysis-dir "${ANALYSIS_DIR}"

bash \
  "${ANALYSIS_DIR}/90_scripts/43_run_mcrabg_phylogeny_nohup.sh" \
  "${ANALYSIS_DIR}" \
  "${PHYLO_ENV}" \
  "${THREADS}"

"${PHYLO_ENV}/bin/python" \
  "${ANALYSIS_DIR}/90_scripts/44_annotate_mcrabg_reference_clades.py" \
  --analysis-dir "${ANALYSIS_DIR}"

bash \
  "${ANALYSIS_DIR}/90_scripts/45_package_phase5c_results.sh" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 5C completed."
