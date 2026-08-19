#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
STRUCTURE_ENV="${4:-${HOME}/anaconda3/envs/mb_mcr_structure}"
THREADS="${5:-16}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/181_prepare_phase10m_paired_HypA_structure_v01.py"
ANALYZE="${ANALYSIS_DIR}/90_scripts/183_analyze_phase10m_paired_HypA_structures_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/184_package_phase10m_paired_HypA_structure_v01.sh"
MAFFT="${PHYLO_ENV}/bin/mafft"
COLABFOLD="${STRUCTURE_ENV}/bin/colabfold_batch"

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/15_paired_HypA_structure"
INPUT="${BASE}/01_inputs"
SEQUENCE="${BASE}/02_sequence_analysis"
PREDICTIONS="${BASE}/03_colabfold_predictions"

for path in \
  "${PYTHON}" \
  "${PREPARE}" \
  "${ANALYZE}" \
  "${PACKAGE}" \
  "${MAFFT}" \
  "${COLABFOLD}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

mkdir -p \
  "${SEQUENCE}" \
  "${PREDICTIONS}"

export PYTHONNOUSERSITE=1
export JAX_COMPILATION_CACHE_DIR="${HOME}/.cache/colabfold_jax"
mkdir -p "${JAX_COMPILATION_CACHE_DIR}"

echo "[STEP 1/6] Preparing paired paralog sequences and candidates."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 2/6] Aligning unique haplotypes and same-genome pairs."

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${SEQUENCE}/paired_HypA_15_unique_haplotypes_v01.faa" \
  > "${SEQUENCE}/paired_HypA_15_unique_haplotypes_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${SEQUENCE}/paired_32_same_genome_HypA_sequences_v01.faa" \
  > "${SEQUENCE}/paired_32_same_genome_HypA_alignment_v01.faa"

echo "[STEP 3/6] Querying the ColabFold MSA server."

"${COLABFOLD}" \
  "${INPUT}/paired_HypA_15_unique_haplotypes_colabfold_v01.faa" \
  "${PREDICTIONS}" \
  --msa-only

echo "[STEP 4/6] Predicting 15 monomer structures."

EXTRA_ARGS=()

if [[ "${USE_PALLAS:-0}" == "1" ]]; then
  EXTRA_ARGS+=(
    --use-pallas
  )
fi

if command -v nvidia-smi >/dev/null 2>&1 \
  && nvidia-smi >/dev/null 2>&1; then
  echo "[INFO] NVIDIA GPU detected."
else
  if [[ "${ALLOW_CPU:-0}" == "1" ]]; then
    echo "[WARN] No GPU detected; using CPU mode."
    EXTRA_ARGS+=(
      --cpu
    )
  else
    echo "[ERROR] No NVIDIA GPU detected." >&2
    echo "Set ALLOW_CPU=1 only if slow CPU prediction is acceptable." >&2
    exit 3
  fi
fi

"${COLABFOLD}" \
  "${INPUT}/paired_HypA_15_unique_haplotypes_colabfold_v01.faa" \
  "${PREDICTIONS}" \
  --num-models 5 \
  --num-recycle 3 \
  --sort-queries-by length \
  "${EXTRA_ARGS[@]}"

echo "[STEP 5/6] Analysing confidence, metal-site geometry and paired structures."

"${PYTHON}" \
  "${ANALYZE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 6/6] Packaging Phase 10M outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10M completed."
