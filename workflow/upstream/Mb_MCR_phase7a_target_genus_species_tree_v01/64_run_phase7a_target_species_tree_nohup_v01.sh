#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PANGENOME_ROOT="${2:-${HOME}/liuyunlong/archaea/Methanobrevibacter_pangenome}"
CORE_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_core}"
PHYLO_ENV="${4:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${5:-16}"

PYTHON="${CORE_ENV}/bin/python"

CURATE_SCRIPT="${ANALYSIS_DIR}/90_scripts/61_curate_target_Methanobrevibacter_v01.py"
MSA_SCRIPT="${ANALYSIS_DIR}/90_scripts/62_extract_authoritative_ar53_MSA_v01.py"
TREE_SCRIPT="${ANALYSIS_DIR}/90_scripts/63_run_phase7a_species_trees_nohup_v01.sh"
PACKAGE_SCRIPT="${ANALYSIS_DIR}/90_scripts/64_package_phase7a_results_v01.sh"

for path in \
  "${CURATE_SCRIPT}" \
  "${MSA_SCRIPT}" \
  "${TREE_SCRIPT}" \
  "${PACKAGE_SCRIPT}"; do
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

echo "[STEP 1/4] Curating GTDB-confirmed Methanobrevibacter."
"${PYTHON}" \
  "${CURATE_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --target-genus Methanobrevibacter \
  --expected-target-genomes 447 \
  --expected-target-clusters 146

echo "[STEP 2/4] Extracting authoritative GTDB ar53 marker MSAs."
"${PYTHON}" \
  "${MSA_SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --pangenome-root "${PANGENOME_ROOT}"

echo "[STEP 3/4] Building genome species trees."
bash \
  "${TREE_SCRIPT}" \
  "${ANALYSIS_DIR}" \
  "${PHYLO_ENV}" \
  "${THREADS}"

echo "[STEP 4/4] Packaging Phase 7A results."
bash \
  "${PACKAGE_SCRIPT}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 7A completed."
