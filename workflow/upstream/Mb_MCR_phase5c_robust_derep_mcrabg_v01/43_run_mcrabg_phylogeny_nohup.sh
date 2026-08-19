#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${3:-16}"

MAFFT="${ENV_PREFIX}/bin/mafft"
CLIPKIT="${ENV_PREFIX}/bin/clipkit"
PYTHON="${ENV_PREFIX}/bin/python"

if [[ -x "${ENV_PREFIX}/bin/iqtree2" ]]; then
  IQTREE="${ENV_PREFIX}/bin/iqtree2"
else
  IQTREE="${ENV_PREFIX}/bin/iqtree"
fi

INPUT_DIR="${ANALYSIS_DIR}/06_mcrabg_phylogeny/01_inputs"
OUT="${ANALYSIS_DIR}/06_mcrabg_phylogeny/02_tree"
mkdir -p "${OUT}"

for gene in mcrA mcrB mcrG; do
  input="${INPUT_DIR}/${gene}_locus_haplotypes_v01.faa"
  aln="${OUT}/${gene}_locus_haplotypes.mafft.faa"
  trim="${OUT}/${gene}_locus_haplotypes.mafft.clipkit.faa"

  if [[ ! -s "${aln}" ]]; then
    "${MAFFT}" \
      --localpair \
      --maxiterate 1000 \
      --thread "${THREADS}" \
      "${input}" > "${aln}.tmp"
    mv "${aln}.tmp" "${aln}"
  fi

  if [[ ! -s "${trim}" ]]; then
    "${CLIPKIT}" \
      "${aln}" \
      -m smart-gap \
      -s aa \
      -t "${THREADS}" \
      -o "${trim}"
  fi
done

CONCAT="${OUT}/McrABG_locus_haplotypes.concat.faa"
PARTITION="${OUT}/McrABG_locus_haplotypes.partitions.nex"
PREFIX="${OUT}/McrABG_locus_haplotypes"

"${PYTHON}" \
  "${ANALYSIS_DIR}/90_scripts/42_concatenate_mcrabg_alignments.py" \
  --mcrA "${OUT}/mcrA_locus_haplotypes.mafft.clipkit.faa" \
  --mcrB "${OUT}/mcrB_locus_haplotypes.mafft.clipkit.faa" \
  --mcrG "${OUT}/mcrG_locus_haplotypes.mafft.clipkit.faa" \
  --output "${CONCAT}" \
  --partition "${PARTITION}"

if [[ ! -s "${PREFIX}.treefile" ]]; then
  "${IQTREE}" \
    -s "${CONCAT}" \
    -p "${PARTITION}" \
    -m MFP+MERGE \
    -B 1000 \
    --alrt 1000 \
    -bnni \
    -T "${THREADS}" \
    --prefix "${PREFIX}"
else
  echo "[INFO] Reusing tree: ${PREFIX}.treefile"
fi

echo "[DONE] Partitioned McrABG tree completed."
