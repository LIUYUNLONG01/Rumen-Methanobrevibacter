#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/163_prepare_phase10j_linked_cassette_origin_v01.py"
CONCAT="${ANALYSIS_DIR}/90_scripts/164_concatenate_linked_cassette_alignments_v01.py"
INTEGRATE="${ANALYSIS_DIR}/90_scripts/166_integrate_phase10j_linked_cassette_origin_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/167_package_phase10j_linked_cassette_origin_v01.sh"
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

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/12_linked_cassette_origin"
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
  echo "[ERROR] IQ-TREE not found in ${PHYLO_ENV}" >&2
  exit 2
}

mkdir -p "${PHYLO}"

export PATH="${ANNOTATION_ENV}/bin:${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/6] Preparing global cassette contexts and sequences."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 2/6] Aligning all-cluster and linked-copy family representatives."

for family in \
  OG0000155 \
  OG0000234 \
  OG0001650 \
  OG0002535; do

  "${MAFFT}" \
    --auto \
    --thread "${THREADS}" \
    "${PHYLO}/${family}_all_cluster_representatives_v01.faa" \
    > "${PHYLO}/${family}_all_cluster_alignment_v01.faa"

  "${MAFFT}" \
    --localpair \
    --maxiterate 1000 \
    --thread "${THREADS}" \
    "${PHYLO}/${family}_8_linked_copies_v01.faa" \
    > "${PHYLO}/${family}_8_linked_alignment_v01.faa"
done

"${PYTHON}" \
  "${CONCAT}" \
  --alignment-dir "${PHYLO}" \
  --output "${PHYLO}/linked_four_gene_cassette_concatenated_alignment_v01.faa" \
  --partition-output "${PHYLO}/linked_four_gene_cassette_partitions_v01.nex"

echo "[STEP 3/6] Building all-family, linked-copy and concatenated trees."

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

for family in \
  OG0000155 \
  OG0000234 \
  OG0001650 \
  OG0002535; do

  run_tree \
    "${PHYLO}/${family}_all_cluster_alignment_v01.faa" \
    "${PHYLO}/${family}_all_cluster_tree_v01"

  run_tree \
    "${PHYLO}/${family}_8_linked_alignment_v01.faa" \
    "${PHYLO}/${family}_8_linked_tree_v01"
done

run_tree \
  "${PHYLO}/linked_four_gene_cassette_concatenated_alignment_v01.faa" \
  "${PHYLO}/linked_four_gene_cassette_tree_v01"

echo "[STEP 4/6] Integrating cassette origin and tree congruence."

"${PYTHON}" \
  "${INTEGRATE}" \
  --analysis-dir "${ANALYSIS_DIR}"

echo "[STEP 5/6] Verifying output completeness."

for path in \
  "${BASE}/00_QA/phase10j_linked_cassette_origin_QA_v01.tsv" \
  "${BASE}/04_tree_congruence/linked_copy_monophyly_by_family_v01.tsv" \
  "${BASE}/04_tree_congruence/linked_cassette_tree_congruence_v01.tsv" \
  "${BASE}/05_summary/phase10j_key_findings_v01.tsv"; do
  [[ -s "${path}" ]] || {
    echo "[ERROR] Expected output missing: ${path}" >&2
    exit 3
  }
done

echo "[STEP 6/6] Packaging Phase 10J outputs."

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10J completed."
