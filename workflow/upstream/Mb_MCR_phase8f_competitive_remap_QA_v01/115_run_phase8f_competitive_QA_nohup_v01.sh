#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
CORE_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_core}"
READ_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_reads}"
THREADS="${4:-16}"
SCORE_MARGIN="${5:-10}"
MIN_IDENTITY="${6:-0.90}"
MIN_BASEQ="${7:-20}"

CORE_PYTHON="${CORE_ENV}/bin/python"

PREPARE="${ANALYSIS_DIR}/90_scripts/111_prepare_McrA_contig_competition_panel_v01.py"
REMAP="${ANALYSIS_DIR}/90_scripts/112_extract_and_competitively_remap_v01.sh"
PARSE="${ANALYSIS_DIR}/90_scripts/113_parse_competitive_McrA_remap_v01.py"
KMER="${ANALYSIS_DIR}/90_scripts/114_compute_candidate_kmer_mappability_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/116_package_phase8f_competitive_QA_v01.sh"

for path in \
  "${CORE_PYTHON}" \
  "${PREPARE}" \
  "${REMAP}" \
  "${PARSE}" \
  "${KMER}" \
  "${PACKAGE}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PYTHONNOUSERSITE=1

echo "[STEP 1/5] Preparing all target McrA-containing contigs."

"${CORE_PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 2/5] Extracting candidate-mapped reads and competitive remapping."

bash \
  "${REMAP}" \
  "${ANALYSIS_DIR}" \
  "${READ_ENV}" \
  "${THREADS}"

echo "[STEP 3/5] Parsing template-level competitive assignments."

"${CORE_PYTHON}" \
  "${PARSE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --score-margin "${SCORE_MARGIN}" \
  --minimum-alignment-identity "${MIN_IDENTITY}" \
  --minimum-base-quality "${MIN_BASEQ}"

echo "[STEP 4/5] Calculating 31/51-mer mappability."

"${CORE_PYTHON}" \
  "${KMER}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --kmer-sizes 31,51

echo "[STEP 5/5] Packaging Phase 8F results."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 8F competitive-remapping QA completed."
