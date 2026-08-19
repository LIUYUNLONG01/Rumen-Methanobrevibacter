#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"
PROMOTER_WINDOW="${5:-300}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/153_prepare_phase10h_HypA_paralog_origin_v01.py"
INTEGRATE="${ANALYSIS_DIR}/90_scripts/155_integrate_phase10h_HypA_paralog_origin_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/156_package_phase10h_HypA_paralog_origin_v01.sh"
MAFFT="${PHYLO_ENV}/bin/mafft"

IQTREE=""

for candidate in \
  "${PHYLO_ENV}/bin/iqtree2" \
  "${PHYLO_ENV}/bin/iqtree3" \
  "${PHYLO_ENV}/bin/iqtree"; do
  if [[ -x "${candidate}" ]]; then
    IQTREE="${candidate}"
    break
  fi
done

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/10_HypA_paralog_origin"
INPUT="${BASE}/01_inputs"
REG="${BASE}/02_regulatory_sequences"
PHYLO="${BASE}/03_HypA_paralog_phylogeny"

for path in \
  "${PYTHON}" \
  "${PREPARE}" \
  "${INTEGRATE}" \
  "${PACKAGE}" \
  "${MAFFT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

[[ -n "${IQTREE}" ]] || {
  echo "[ERROR] IQ-TREE was not found in ${PHYLO_ENV}" >&2
  exit 2
}

mkdir -p \
  "${REG}" \
  "${PHYLO}"

export PATH="${ANNOTATION_ENV}/bin:${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/5] Preparing all K04651 paralogs and regulatory sequences."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --promoter-window-bp "${PROMOTER_WINDOW}"

echo "[STEP 2/5] Aligning all HypA haplotypes and regulatory intervals."

"${MAFFT}" \
  --auto \
  --thread "${THREADS}" \
  "${PHYLO}/K04651_HypA_all_haplotype_sequences_v01.faa" \
  > "${PHYLO}/K04651_HypA_all_haplotype_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${PHYLO}/OG0002535_MCRII_linked_HypA_haplotypes_v01.faa" \
  > "${PHYLO}/OG0002535_MCRII_linked_HypA_alignment_v01.faa"

"${MAFFT}" \
  --auto \
  --thread "${THREADS}" \
  "${REG}/HypA_mcrB_full_intergenic_oriented_v01.fna" \
  > "${REG}/HypA_mcrB_full_intergenic_alignment_v01.fna"

"${MAFFT}" \
  --auto \
  --thread "${THREADS}" \
  "${REG}/HypA_upstream_300bp_oriented_v01.fna" \
  > "${REG}/HypA_upstream_300bp_alignment_v01.fna"

"${MAFFT}" \
  --auto \
  --thread "${THREADS}" \
  "${REG}/mcrB_upstream_300bp_oriented_v01.fna" \
  > "${REG}/mcrB_upstream_300bp_alignment_v01.fna"

echo "[STEP 3/5] Building the combined K04651 HypA paralog tree."

if [[ ! -s "${PHYLO}/K04651_HypA_all_haplotype_tree_v01.treefile" ]]; then
  "${IQTREE}" \
    -s "${PHYLO}/K04651_HypA_all_haplotype_alignment_v01.faa" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -T AUTO \
    --prefix "${PHYLO}/K04651_HypA_all_haplotype_tree_v01"
fi

echo "[STEP 4/5] Integrating ancestral origin, exact concordance and conditional modules."

"${PYTHON}" \
  "${INTEGRATE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 5/5] Packaging Phase 10H outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10H completed."
