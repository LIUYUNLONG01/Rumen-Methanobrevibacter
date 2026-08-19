#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8c_C452A_lineage_audit_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

RESULT_DIR="13_C452A_lineage_audit"

REQUIRED=(
  "${RESULT_DIR}/01_tables/MCRII_McrA27_C452_codon_and_contig_audit_v01.tsv"
  "${RESULT_DIR}/01_tables/MCRII_McrA14_haplotype_C452_codon_summary_v01.tsv"
  "${RESULT_DIR}/01_tables/MCRII_C452_state_summary_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_codon_state_unrooted_split_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_variant_pairwise_independence_audit_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_phase8b_phase8c_concordance_v01.tsv"
  "${RESULT_DIR}/01_tables/C452A_evidence_scorecard_v02.tsv"
  "${RESULT_DIR}/01_tables/C452A_interpretation_guardrails_v01.md"
  "${RESULT_DIR}/01_tables/phase8c_C452A_lineage_audit_QA_summary_v01.tsv"
  "${RESULT_DIR}/02_sequences/MCRII_McrA27_C452_codon_flanks_183nt_v01.fna"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${RESULT_DIR}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 8C result package:"
echo "${OUT}"
