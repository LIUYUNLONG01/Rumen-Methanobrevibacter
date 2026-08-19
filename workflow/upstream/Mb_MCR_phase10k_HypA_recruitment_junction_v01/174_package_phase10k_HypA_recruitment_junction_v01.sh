#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10k_HypA_recruitment_junction_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"
BASE="20_rumen_pangenome/13_HypA_recruitment_junction"

REQUIRED=(
  "${BASE}/00_QA/phase10k_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10k_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10k_HypA_recruitment_junction_QA_v01.tsv"
  "${BASE}/00_QA/phase10k_expected_checks_v01.tsv"
  "${BASE}/00_QA/linked_16_sequence_anchor_contig_audit_v01.tsv"
  "${BASE}/00_QA/nonlinked_30_sequence_anchor_contig_audit_v01.tsv"
  "${BASE}/01_inputs/linked_8_nucleotide_representatives_v01.tsv"
  "${BASE}/02_recipient_context/global_triple_flanking_contexts_v01.tsv.gz"
  "${BASE}/02_recipient_context/global_triple_context_cluster_representatives_v01.tsv"
  "${BASE}/02_recipient_context/nonlinked_30_OG0001650_5prime_flank_registry_v01.tsv"
  "${BASE}/03_nucleotide_sequences/linked_16_junction_sequence_registry_v01.tsv"
  "${BASE}/03_nucleotide_sequences/nonlinked_30_OG0001650_5prime_flanks_v01.fna"
  "${BASE}/03_nucleotide_sequences/OG0001650_5prime_sites_linked8_control30_v01.fna"
  "${BASE}/04_phylogeny/linked_8_full_linked_segment_alignment_v01.fna"
  "${BASE}/05_junction_analysis/linked_vs_control_context_diversity_v01.tsv"
  "${BASE}/05_junction_analysis/OG0001650_5prime_neighbor_distribution_v01.tsv"
  "${BASE}/05_junction_analysis/linked_sequence_identity_summary_v01.tsv"
  "${BASE}/05_junction_analysis/linked_full_segment_sliding_conservation_v01.tsv"
  "${BASE}/05_junction_analysis/linked_vs_control_kmer_enrichment_v01.tsv.gz"
  "${BASE}/05_junction_analysis/junction_tree_congruence_v01.tsv"
  "${BASE}/05_junction_analysis/junction_history_affinity_v01.tsv"
  "${BASE}/05_junction_analysis/HypA_boundary_direct_repeat_candidates_v01.tsv"
  "${BASE}/06_summary/phase10k_key_findings_v01.tsv"
  "${BASE}/06_summary/phase10k_interpretation_framework_v01.md"
)

for sequence in \
  triple_concat_cds \
  triple_HypA_intergenic \
  HypA_cds \
  HypA_mcrB_intergenic \
  mcrB_cds; do
  REQUIRED+=(
    "${BASE}/04_phylogeny/linked_8_${sequence}_alignment_v01.fna"
    "${BASE}/04_phylogeny/linked_8_${sequence}_tree_v01.treefile"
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
  echo "[ERROR] Phase 10K package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10K package:"
echo "${OUT}"
