#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"
PERMUTATIONS="${5:-999}"

PYTHON="${CORE_ENV}/bin/python"
PREP_SCRIPT="${ANALYSIS_DIR}/90_scripts/68_prepare_target_mcr_evolution_v01.py"
TREE_SCRIPT="${ANALYSIS_DIR}/90_scripts/69_run_target_mcr_gene_trees_nohup_v01.sh"
ANALYSIS_SCRIPT="${ANALYSIS_DIR}/90_scripts/70_analyze_target_mcr_species_tree_v01.py"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/71_package_phase7b_results_v01.sh"

for path in "${PREP_SCRIPT}" "${TREE_SCRIPT}" "${ANALYSIS_SCRIPT}" "${PACKAGE_SCRIPT}"; do
  [[ -f "${path}" ]] || {
    echo "[ERROR] Required script missing: ${path}" >&2
    exit 2
  }
done
[[ -x "${PYTHON}" ]] || {
  echo "[ERROR] Core Python missing: ${PYTHON}" >&2
  exit 2
}

export PYTHONNOUSERSITE=1

 echo "[STEP 1/4] Preparing target MCR alignments, rooted species tree and annotations."
"${PYTHON}" "${PREP_SCRIPT}" --analysis-dir "${ANALYSIS_DIR}"

 echo "[STEP 2/4] Building target McrA69 and McrABG84 gene trees."
bash "${TREE_SCRIPT}" "${ANALYSIS_DIR}" "${PHYLO_ENV}" "${THREADS}"

 echo "[STEP 3/4] Quantifying MCR lineage distribution and species-tree congruence."
"${PYTHON}" "${ANALYSIS_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --permutations "${PERMUTATIONS}"

 echo "[STEP 4/4] Packaging Phase 7B results."
bash "${PACKAGE_SCRIPT}" "${ANALYSIS_DIR}"

echo "[DONE] Phase 7B completed."
