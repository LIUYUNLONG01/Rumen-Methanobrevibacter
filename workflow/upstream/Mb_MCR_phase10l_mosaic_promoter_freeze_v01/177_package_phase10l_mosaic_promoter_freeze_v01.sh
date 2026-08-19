#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10l_mosaic_promoter_freeze_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/14_mosaic_promoter_freeze"

REQUIRED=(
  "${BASE}/00_QA/phase10l_mosaic_promoter_freeze_QA_v01.tsv"
  "${BASE}/00_QA/phase10l_expected_checks_v01.tsv"
  "${BASE}/01_inputs/linked_component_alignment_partitions_v01.tsv"
  "${BASE}/01_inputs/linked_8_component_concatenated_alignment_v01.fna"
  "${BASE}/02_mosaic_scan/linked_locus_sliding_window_ancestry_affinity_v01.tsv"
  "${BASE}/02_mosaic_scan/partition_window_ancestry_summary_v01.tsv"
  "${BASE}/02_mosaic_scan/linked_16_component_exact_haplotype_assignments_v01.tsv"
  "${BASE}/02_mosaic_scan/linked_component_haplotype_concordance_v01.tsv"
  "${BASE}/03_motif_and_boundary/recipient_site_control_length_audit_v01.tsv"
  "${BASE}/03_motif_and_boundary/length_matched_recipient_site_kmer_enrichment_v01.tsv.gz"
  "${BASE}/03_motif_and_boundary/HypA_proximal_position_conserved_motifs_all_v01.tsv"
  "${BASE}/03_motif_and_boundary/HypA_proximal_nonredundant_motif_candidates_v01.tsv"
  "${BASE}/03_motif_and_boundary/true_outer_boundary_repeat_audit_v01.tsv"
  "${BASE}/04_summary/final_evolutionary_model_evidence_matrix_v01.tsv"
  "${BASE}/04_summary/phase10l_key_findings_v01.tsv"
  "${BASE}/04_summary/phase10l_final_interpretation_v01.md"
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
  echo "[ERROR] Phase 10L package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10L package:"
echo "${OUT}"
