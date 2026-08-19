#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
PAN_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_pangenome}"
SEARCH_THREADS="${4:-16}"
ANALYSIS_THREADS="${5:-4}"
SEARCH_PROGRAM="${6:-diamond}"

PREPARE="${ANALYSIS_DIR}/90_scripts/129_prepare_orthofinder_R447_input_v01.py"
SUMMARIZE="${ANALYSIS_DIR}/90_scripts/131_summarize_orthofinder_R447_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/132_package_phase10b_orthogroups_v01.sh"

CORE_PYTHON="${CORE_ENV}/bin/python"
PAN_PYTHON="${PAN_ENV}/bin/python"
ORTHOFINDER="${PAN_ENV}/bin/orthofinder"

INPUT_DIR="${ANALYSIS_DIR}/20_rumen_pangenome/04_orthogroups/00_inputs/R447_ALL_TARGET_proteomes_v01"
RUN_PARENT="${ANALYSIS_DIR}/20_rumen_pangenome/04_orthogroups/01_orthofinder_run"
RUN_DIR="${RUN_PARENT}/R447_OG_v01"
VERSION_DIR="${ANALYSIS_DIR}/20_rumen_pangenome/04_orthogroups/00_input_QA"

find_results_dir() {
  local direct_key="${RUN_DIR}/Orthogroups/Orthogroups.GeneCount.tsv"

  if [[ -s "${direct_key}" ]]; then
    printf '%s\n' "${RUN_DIR}"
    return 0
  fi

  local discovered_key
  discovered_key="$(
    find "${RUN_DIR}"       -maxdepth 4       -type f       -path "*/Orthogroups/Orthogroups.GeneCount.tsv"       -print       2>/dev/null       | sort       | head -n 1
  )"

  if [[ -n "${discovered_key}" ]]; then
    dirname "$(
      dirname "${discovered_key}"
    )"
    return 0
  fi

  return 1
}

for path in \
  "${PREPARE}" \
  "${SUMMARIZE}" \
  "${PACKAGE}" \
  "${CORE_PYTHON}" \
  "${PAN_PYTHON}" \
  "${ORTHOFINDER}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PATH="${PAN_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

mkdir -p \
  "${RUN_PARENT}" \
  "${VERSION_DIR}"

echo "[STEP 1/4] Preparing and fingerprinting 447 proteomes."

"${CORE_PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --threads 8

echo "[STEP 2/4] Checking the pangenome environment."

bash \
  "${ANALYSIS_DIR}/90_scripts/127_check_mb_mcr_pangenome_env_v01.sh" \
  "${PAN_ENV}"

"${ORTHOFINDER}" -h \
  > "${VERSION_DIR}/orthofinder_help_phase10b_v01.txt" \
  2>&1 || true

"${PAN_ENV}/bin/conda" list \
  > /dev/null \
  2>&1 || true

RESULTS_DIR="$(
  find_results_dir     || true
)"

if [[ -n "${RESULTS_DIR}" ]]; then
  echo "[INFO] Completed OrthoFinder output already exists."
  echo "[INFO] Reusing: ${RESULTS_DIR}"
else
  if [[ -e "${RUN_DIR}" ]]; then
    echo "[ERROR] An incomplete OrthoFinder run directory exists:" >&2
    echo "${RUN_DIR}" >&2
    echo "[ERROR] Rename or remove it only after inspecting the run log." >&2
    exit 3
  fi

  CURRENT_LIMIT="$(ulimit -n)"
  echo "[INFO] Current open-file limit: ${CURRENT_LIMIT}"

  ulimit -n 65535 \
    2>/dev/null || true

  echo "[INFO] Open-file limit used: $(ulimit -n)"
  echo "[INFO] Starting OrthoFinder orthogroup-only analysis."
  echo "[INFO] Proteomes: 447"
  echo "[INFO] Proteins: 701799"
  echo "[INFO] Search program: ${SEARCH_PROGRAM}"
  echo "[INFO] Search threads: ${SEARCH_THREADS}"
  echo "[INFO] Internal analysis threads: ${ANALYSIS_THREADS}"
  echo "[INFO] MCL inflation: 1.5"
  echo "[INFO] Short proteins are retained and separately flagged."

  "${ORTHOFINDER}" \
    -f "${INPUT_DIR}" \
    -S "${SEARCH_PROGRAM}" \
    -t "${SEARCH_THREADS}" \
    -a "${ANALYSIS_THREADS}" \
    -I 1.5 \
    -og \
    -X \
    -o "${RUN_DIR}"
fi

[[ -s "${KEY_OUTPUT}" ]] || {
  echo "[ERROR] OrthoFinder ended without the expected gene-count matrix:" >&2
  echo "${KEY_OUTPUT}" >&2
  exit 4
}

echo "[STEP 3/4] Building unified family matrices and QA."

"${PAN_PYTHON}" \
  "${SUMMARIZE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --results-dir "${RUN_DIR}"

echo "[STEP 4/4] Packaging Phase 10B summaries."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10B completed."
