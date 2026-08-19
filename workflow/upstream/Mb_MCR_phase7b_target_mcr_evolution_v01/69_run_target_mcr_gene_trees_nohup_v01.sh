#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
PHYLO_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${3:-16}"

IQTREE=""
for candidate in "${PHYLO_ENV}/bin/iqtree2" "${PHYLO_ENV}/bin/iqtree"; do
  if [[ -x "${candidate}" ]]; then
    IQTREE="${candidate}"
    break
  fi
done

[[ -n "${IQTREE}" ]] || {
  echo "[ERROR] IQ-TREE executable not found in: ${PHYLO_ENV}" >&2
  exit 2
}

[[ "${THREADS}" =~ ^[0-9]+$ ]] && [[ "${THREADS}" -ge 1 ]] || {
  echo "[ERROR] THREADS must be a positive integer." >&2
  exit 2
}

INPUT_DIR="${ANALYSIS_DIR}/10_target_mcr_evolution/01_inputs"
TREE_ROOT="${ANALYSIS_DIR}/10_target_mcr_evolution/02_gene_trees"
mkdir -p "${TREE_ROOT}"

export PATH="${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

run_mcra() {
  local alignment="${INPUT_DIR}/Methanobrevibacter_McrA69_aligned_v01.faa"
  local outdir="${TREE_ROOT}/McrA69"
  local prefix="${outdir}/Methanobrevibacter_McrA69"
  local stamp

  [[ -s "${alignment}" ]] || {
    echo "[ERROR] McrA alignment missing: ${alignment}" >&2
    exit 3
  }

  if [[ -s "${prefix}.contree" ]]; then
    echo "[INFO] Reusing completed McrA69 tree: ${prefix}.contree"
    return
  fi

  if [[ -d "${outdir}" ]]; then
    stamp="$(date -u +%Y%m%dT%H%M%SZ)"
    mv "${outdir}" "${outdir}_incomplete_${stamp}"
  fi
  mkdir -p "${outdir}"

  "${IQTREE}" \
    -s "${alignment}" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -bnni \
    -T "${THREADS}" \
    --prefix "${prefix}"

  [[ -s "${prefix}.contree" ]] || {
    echo "[ERROR] McrA69 consensus tree missing." >&2
    exit 4
  }
}

run_mcrabg() {
  local alignment="${INPUT_DIR}/Methanobrevibacter_McrABG84_aligned_v01.faa"
  local partitions="${INPUT_DIR}/Methanobrevibacter_McrABG84_partitions_v01.nex"
  local outdir="${TREE_ROOT}/McrABG84"
  local prefix="${outdir}/Methanobrevibacter_McrABG84"
  local stamp

  [[ -s "${alignment}" ]] || {
    echo "[ERROR] McrABG alignment missing: ${alignment}" >&2
    exit 3
  }
  [[ -s "${partitions}" ]] || {
    echo "[ERROR] McrABG partitions missing: ${partitions}" >&2
    exit 3
  }

  if [[ -s "${prefix}.contree" ]]; then
    echo "[INFO] Reusing completed McrABG84 tree: ${prefix}.contree"
    return
  fi

  if [[ -d "${outdir}" ]]; then
    stamp="$(date -u +%Y%m%dT%H%M%SZ)"
    mv "${outdir}" "${outdir}_incomplete_${stamp}"
  fi
  mkdir -p "${outdir}"

  "${IQTREE}" \
    -s "${alignment}" \
    -p "${partitions}" \
    -m MFP+MERGE \
    -B 1000 \
    --alrt 1000 \
    -bnni \
    -T "${THREADS}" \
    --prefix "${prefix}"

  [[ -s "${prefix}.contree" ]] || {
    echo "[ERROR] McrABG84 consensus tree missing." >&2
    exit 4
  }
}

run_mcra
run_mcrabg

echo "[DONE] Target McrA69 and McrABG84 trees completed."
