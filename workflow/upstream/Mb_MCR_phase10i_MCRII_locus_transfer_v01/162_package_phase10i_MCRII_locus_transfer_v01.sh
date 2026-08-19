#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10i_MCRII_locus_transfer_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/11_MCRII_locus_transfer"

REQUIRED=(
  "${BASE}/00_QA/phase10i_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10i_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10i_MCRII_locus_transfer_QA_v01.tsv"
  "${BASE}/00_QA/phase10i_expected_checks_v01.tsv"
  "${BASE}/01_inputs/MCRII_17_locus_representatives_v01.tsv"
  "${BASE}/02_neighborhoods/MCRII_17_selected_locus_neighborhoods_v01.tsv.gz"
  "${BASE}/02_neighborhoods/MCRII_17_family_presence_by_window_v01.tsv.gz"
  "${BASE}/02_neighborhoods/MCRII_17_normalized_neighborhood_order_v01.tsv.gz"
  "${BASE}/02_neighborhoods/MCRII_17_ordered_neighborhood_signatures_v01.tsv"
  "${BASE}/03_phylogeny/MCRII_17_McrA_alignment_v01.faa"
  "${BASE}/03_phylogeny/MCRII_17_McrA_tree_v01.treefile"
  "${BASE}/03_phylogeny/MCRII_17_McrB_alignment_v01.faa"
  "${BASE}/03_phylogeny/MCRII_17_McrB_tree_v01.treefile"
  "${BASE}/03_phylogeny/MCRII_17_McrAB_concatenated_alignment_v01.faa"
  "${BASE}/03_phylogeny/MCRII_17_McrAB_tree_v01.treefile"
  "${BASE}/03_phylogeny/OG0002535_8_cluster_alignment_v01.faa"
  "${BASE}/03_phylogeny/OG0002535_8_cluster_tree_v01.treefile"
  "${BASE}/04_tree_congruence/linked_HypA_trait_clustering_across_trees_v01.tsv"
  "${BASE}/04_tree_congruence/tree_RF_and_distance_congruence_v01.tsv"
  "${BASE}/04_tree_congruence/linked_HypA_vs_species_and_MCR_trees_v01.tsv"
  "${BASE}/04_tree_congruence/linked_HypA_paralog_monophyly_v01.tsv"
  "${BASE}/05_locus_boundaries/MCRII_linked_vs_unlinked_family_enrichment_v01.tsv"
  "${BASE}/05_locus_boundaries/linked_MCRII_shared_family_block_v01.tsv"
  "${BASE}/05_locus_boundaries/MCRII_neighborhood_signature_diversity_v01.tsv"
  "${BASE}/06_summary/phase10i_key_findings_v01.tsv"
  "${BASE}/06_summary/phase10i_interpretation_framework_v01.md"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${BASE}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10I package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10I package:"
echo "${OUT}"
