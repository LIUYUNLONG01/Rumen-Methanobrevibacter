#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/158_prepare_phase10i_MCRII_locus_transfer_v01.py"
CONCAT="${ANALYSIS_DIR}/90_scripts/159_concatenate_McrAB_alignment_v01.py"
INTEGRATE="${ANALYSIS_DIR}/90_scripts/161_integrate_phase10i_MCRII_locus_transfer_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/162_package_phase10i_MCRII_locus_transfer_v01.sh"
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

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/11_MCRII_locus_transfer"
PHYLO="${BASE}/03_phylogeny"

for path in \
  "${PYTHON}" \
  "${PREPARE}" \
  "${CONCAT}" \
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

mkdir -p "${PHYLO}"

export PATH="${ANNOTATION_ENV}/bin:${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/6] Preparing 17 MCRII locus representatives."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 2/6] Aligning McrA, McrB and linked HypA representatives."

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${PHYLO}/MCRII_17_McrA_representatives_v01.faa" \
  > "${PHYLO}/MCRII_17_McrA_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${PHYLO}/MCRII_17_McrB_representatives_v01.faa" \
  > "${PHYLO}/MCRII_17_McrB_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${PHYLO}/OG0002535_8_cluster_representatives_v01.faa" \
  > "${PHYLO}/OG0002535_8_cluster_alignment_v01.faa"

"${PYTHON}" \
  "${CONCAT}" \
  --mcra-alignment "${PHYLO}/MCRII_17_McrA_alignment_v01.faa" \
  --mcrb-alignment "${PHYLO}/MCRII_17_McrB_alignment_v01.faa" \
  --output "${PHYLO}/MCRII_17_McrAB_concatenated_alignment_v01.faa" \
  --partition-output "${PHYLO}/MCRII_17_McrAB_partitions_v01.nex"

echo "[STEP 3/6] Building McrA, McrB, McrAB and HypA trees."

run_tree() {
  local alignment="$1"
  local prefix="$2"

  if [[ ! -s "${prefix}.treefile" ]]; then
    "${IQTREE}" \
      -s "${alignment}" \
      -m MFP \
      -B 1000 \
      --alrt 1000 \
      -T AUTO \
      --prefix "${prefix}"
  fi
}

run_tree \
  "${PHYLO}/MCRII_17_McrA_alignment_v01.faa" \
  "${PHYLO}/MCRII_17_McrA_tree_v01"

run_tree \
  "${PHYLO}/MCRII_17_McrB_alignment_v01.faa" \
  "${PHYLO}/MCRII_17_McrB_tree_v01"

run_tree \
  "${PHYLO}/MCRII_17_McrAB_concatenated_alignment_v01.faa" \
  "${PHYLO}/MCRII_17_McrAB_tree_v01"

run_tree \
  "${PHYLO}/OG0002535_8_cluster_alignment_v01.faa" \
  "${PHYLO}/OG0002535_8_cluster_tree_v01"

echo "[STEP 4/6] Comparing species, MCRII-locus and HypA histories."

"${PYTHON}" \
  "${INTEGRATE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 5/6] Verifying all transfer-model outputs."

for path in \
  "${BASE}/00_QA/phase10i_MCRII_locus_transfer_QA_v01.tsv" \
  "${BASE}/04_tree_congruence/linked_HypA_trait_clustering_across_trees_v01.tsv" \
  "${BASE}/04_tree_congruence/tree_RF_and_distance_congruence_v01.tsv" \
  "${BASE}/05_locus_boundaries/MCRII_linked_vs_unlinked_family_enrichment_v01.tsv" \
  "${BASE}/06_summary/phase10i_key_findings_v01.tsv"; do
  [[ -s "${path}" ]] || {
    echo "[ERROR] Expected Phase 10I output missing: ${path}" >&2
    exit 3
  }
done

echo "[STEP 6/6] Packaging Phase 10I outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10I completed."
