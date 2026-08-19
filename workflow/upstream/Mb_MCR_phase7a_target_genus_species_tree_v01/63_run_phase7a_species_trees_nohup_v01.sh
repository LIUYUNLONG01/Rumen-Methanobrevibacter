#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PHYLO_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${3:-16}"

IQTREE=""

for candidate in \
  "${PHYLO_ENV}/bin/iqtree2" \
  "${PHYLO_ENV}/bin/iqtree"; do
  if [[ -x "${candidate}" ]]; then
    IQTREE="${candidate}"
    break
  fi
done

[[ -n "${IQTREE}" ]] || {
  echo "[ERROR] IQ-TREE executable not found in: ${PHYLO_ENV}" >&2
  exit 2
}

INPUT_DIR="${ANALYSIS_DIR}/09_target_genus/03_species_tree/01_inputs"
TREE_ROOT="${ANALYSIS_DIR}/09_target_genus/03_species_tree/02_iqtree"

[[ -d "${INPUT_DIR}" ]] || {
  echo "[ERROR] Species-tree input directory missing: ${INPUT_DIR}" >&2
  exit 2
}

[[ "${THREADS}" =~ ^[0-9]+$ ]] && [[ "${THREADS}" -ge 1 ]] || {
  echo "[ERROR] THREADS must be a positive integer." >&2
  exit 2
}

export PATH="${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

mkdir -p "${TREE_ROOT}"

run_tree() {
  local label="$1"
  local alignment="$2"
  local tree_dir="${TREE_ROOT}/${label}"
  local prefix="${tree_dir}/${label}"
  local complete_tree="${prefix}.contree"
  local stamp

  [[ -s "${alignment}" ]] || {
    echo "[ERROR] Alignment missing: ${alignment}" >&2
    exit 3
  }

  if [[ -s "${complete_tree}" ]]; then
    echo "[INFO] Reusing completed tree: ${complete_tree}"
    return
  fi

  if [[ -d "${tree_dir}" ]]; then
    stamp="$(date -u +%Y%m%dT%H%M%SZ)"
    mv "${tree_dir}" "${tree_dir}_incomplete_${stamp}"
  fi

  mkdir -p "${tree_dir}"

  echo "[INFO] Building species tree: ${label}"
  echo "[INFO] Alignment: ${alignment}"
  echo "[INFO] IQ-TREE: ${IQTREE}"
  echo "[INFO] Threads: ${THREADS}"

  "${IQTREE}" \
    -s "${alignment}" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -T "${THREADS}" \
    --prefix "${prefix}"

  [[ -s "${complete_tree}" ]] || {
    echo "[ERROR] Consensus tree missing: ${complete_tree}" >&2
    exit 4
  }

  echo "[DONE] ${label}: ${complete_tree}"
}

run_tree \
  "all398_ar53" \
  "${INPUT_DIR}/all398_ar53_user_msa_v01.faa"

run_tree \
  "Methanobacteriaceae_ar53" \
  "${INPUT_DIR}/Methanobacteriaceae_ar53_user_msa_v01.faa"

run_tree \
  "Methanobrevibacter146_ar53" \
  "${INPUT_DIR}/Methanobrevibacter146_ar53_user_msa_v01.faa"

echo "[DONE] All Phase 7A species trees completed."
