#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8d_candidate_locus_read_manifest_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

RESULT_DIR="14_C452A_candidate_locus_validation"

REQUIRED=(
  "${RESULT_DIR}/01_tables/C452A_candidate_contig_boundary_corrected_v01.tsv"
  "${RESULT_DIR}/01_tables/phase8d_candidate_contig_QA_summary_v01.tsv"
  "${RESULT_DIR}/02_sequences/C452A_candidate_full_contigs_v01.fna"
  "${RESULT_DIR}/02_sequences/C452A_candidate_McrA_10kb_neighborhoods_v01.fna"
  "${RESULT_DIR}/02_sequences/C452A_candidate_183nt_allele_windows_v01.fna"
  "${RESULT_DIR}/03_read_manifest/C452A_candidate_metadata_hits_v01.tsv"
  "${RESULT_DIR}/03_read_manifest/C452A_raw_read_validation_manifest_template_v01.tsv"
  "${RESULT_DIR}/03_read_manifest/C452A_metadata_search_roots_v01.tsv"
  "${RESULT_DIR}/03_read_manifest/phase8d_read_manifest_QA_summary_v01.tsv"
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

echo "[DONE] Phase 8D result package:"
echo "${OUT}"
