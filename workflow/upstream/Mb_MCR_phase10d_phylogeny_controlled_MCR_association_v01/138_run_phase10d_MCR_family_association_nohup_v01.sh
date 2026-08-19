#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PAN_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_pangenome}"
BOOTSTRAPS="${3:-2000}"
TRAIT_PERMUTATIONS="${4:-5000}"
SEED="${5:-20260729}"

PYTHON="${PAN_ENV}/bin/python"
SCRIPT="${ANALYSIS_DIR}/90_scripts/137_analyze_phylogeny_controlled_MCR_family_associations_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/139_package_phase10d_MCR_family_associations_v01.sh"

for path in \
  "${PYTHON}" \
  "${SCRIPT}" \
  "${PACKAGE}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/2] Running phylogeny-controlled MCR-family associations."

"${PYTHON}" \
  "${SCRIPT}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --bootstraps "${BOOTSTRAPS}" \
  --trait-permutations "${TRAIT_PERMUTATIONS}" \
  --seed "${SEED}"

echo "[STEP 2/2] Packaging Phase 10D outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10D completed."
