#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${3:-16}"

MAFFT="${ENV_PREFIX}/bin/mafft"
CLIPKIT="${ENV_PREFIX}/bin/clipkit"
SEQKIT="${ENV_PREFIX}/bin/seqkit"

if [[ -x "${ENV_PREFIX}/bin/iqtree2" ]]; then
  IQTREE="${ENV_PREFIX}/bin/iqtree2"
elif [[ -x "${ENV_PREFIX}/bin/iqtree" ]]; then
  IQTREE="${ENV_PREFIX}/bin/iqtree"
else
  echo "[ERROR] IQ-TREE not found: ${ENV_PREFIX}" >&2
  exit 2
fi

INPUT="${ANALYSIS_DIR}/06_mcra_phylogeny/01_curated_inputs/mcrA_exact_haplotypes_v01.faa"
OUT="${ANALYSIS_DIR}/06_mcra_phylogeny/02_tree"
PREFIX="${OUT}/mcrA_exact_haplotypes"
ALN="${PREFIX}.mafft.faa"
TRIM="${PREFIX}.mafft.clipkit.faa"

[[ -x "${MAFFT}" ]] || exit 2
[[ -x "${CLIPKIT}" ]] || exit 2
[[ -x "${SEQKIT}" ]] || exit 2
[[ -s "${INPUT}" ]] || {
  echo "[ERROR] Input haplotypes missing: ${INPUT}" >&2
  exit 2
}

mkdir -p "${OUT}"

"${SEQKIT}" stats -a -T "${INPUT}" \
  > "${PREFIX}.input_seqkit_stats.tsv"

if [[ ! -s "${ALN}" ]]; then
  "${MAFFT}" \
    --localpair \
    --maxiterate 1000 \
    --thread "${THREADS}" \
    "${INPUT}" \
    > "${ALN}.tmp"
  mv "${ALN}.tmp" "${ALN}"
else
  echo "[INFO] Reusing alignment: ${ALN}"
fi

"${SEQKIT}" stats -a -T "${ALN}" \
  > "${PREFIX}.alignment_seqkit_stats.tsv"

if [[ ! -s "${TRIM}" ]]; then
  "${CLIPKIT}" \
    "${ALN}" \
    -m smart-gap \
    -s aa \
    -t "${THREADS}" \
    -l \
    --report_json "${PREFIX}.clipkit_report.json" \
    -o "${TRIM}"
else
  echo "[INFO] Reusing trimmed alignment: ${TRIM}"
fi

"${SEQKIT}" stats -a -T "${TRIM}" \
  > "${PREFIX}.trimmed_seqkit_stats.tsv"

if [[ ! -s "${PREFIX}.treefile" ]]; then
  "${IQTREE}" \
    -s "${TRIM}" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -bnni \
    -T "${THREADS}" \
    --prefix "${PREFIX}"
else
  echo "[INFO] Reusing tree: ${PREFIX}.treefile"
fi

echo "[DONE] McrA preliminary tree completed."
echo "${PREFIX}.treefile"
