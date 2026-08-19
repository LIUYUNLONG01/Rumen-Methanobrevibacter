#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10j_linked_cassette_origin_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/12_linked_cassette_origin"

REQUIRED=(
  "${BASE}/00_QA/phase10j_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10j_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10j_linked_cassette_origin_QA_v01.tsv"
  "${BASE}/00_QA/phase10j_expected_checks_v01.tsv"
  "${BASE}/01_inputs/linked_cassette_family_registry_v01.tsv"
  "${BASE}/01_inputs/four_family_cluster_representatives_v01.tsv"
  "${BASE}/01_inputs/linked_8_locus_cassette_spacing_v01.tsv"
  "${BASE}/01_inputs/linked_8_locus_cassette_functional_annotations_v01.tsv"
  "${BASE}/02_global_context/four_family_all_protein_instances_v01.tsv.gz"
  "${BASE}/02_global_context/global_electron_transfer_triple_occurrences_v01.tsv"
  "${BASE}/02_global_context/global_four_gene_cassette_occurrences_v01.tsv"
  "${BASE}/03_phylogeny/linked_four_gene_cassette_concatenated_alignment_v01.faa"
  "${BASE}/03_phylogeny/linked_four_gene_cassette_tree_v01.treefile"
  "${BASE}/04_tree_congruence/linked_copy_monophyly_by_family_v01.tsv"
  "${BASE}/04_tree_congruence/linked_cassette_tree_congruence_v01.tsv"
  "${BASE}/05_summary/global_cassette_context_summary_v01.tsv"
  "${BASE}/05_summary/linked_cassette_position_conservation_v01.tsv"
  "${BASE}/05_summary/linked_neighborhood_mobility_marker_hits_v01.tsv"
  "${BASE}/05_summary/phase10j_key_findings_v01.tsv"
  "${BASE}/05_summary/phase10j_interpretation_framework_v01.md"
)

for family in \
  OG0000155 \
  OG0000234 \
  OG0001650 \
  OG0002535; do
  REQUIRED+=(
    "${BASE}/03_phylogeny/${family}_all_cluster_alignment_v01.faa"
    "${BASE}/03_phylogeny/${family}_all_cluster_tree_v01.treefile"
    "${BASE}/03_phylogeny/${family}_8_linked_alignment_v01.faa"
    "${BASE}/03_phylogeny/${family}_8_linked_tree_v01.treefile"
  )
done

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${BASE}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10J package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10J package:"
echo "${OUT}"
