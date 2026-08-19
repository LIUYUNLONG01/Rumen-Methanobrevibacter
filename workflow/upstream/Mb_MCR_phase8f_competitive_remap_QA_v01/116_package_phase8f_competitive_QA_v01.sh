#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8f_competitive_remap_QA_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="17_competitive_McrA_contig_QA"

REQUIRED=(
  "${BASE}/00_inputs/Methanobrevibacter_McrA_contig_competition_manifest_v01.tsv"
  "${BASE}/00_inputs/Methanobrevibacter_McrA242_source_contig_resolution_v01.tsv"
  "${BASE}/00_inputs/A_candidate_competition_metadata_v01.tsv"
  "${BASE}/00_inputs/competition_panel_QA_v01.tsv"
  "${BASE}/01_competitive_remap/00_extracted_reads/read_extraction_QA_v01.tsv"
  "${BASE}/02_results/ERR3525315_template_competitive_assignments_v01.tsv"
  "${BASE}/02_results/ERR3525315_focal_template_competitive_assignments_v01.tsv"
  "${BASE}/02_results/ERR3525315_best_alternative_competitors_v01.tsv"
  "${BASE}/02_results/phase8f_competitive_remap_QA_v01.tsv"
  "${BASE}/03_kmer_mappability/A_candidate_kmer_mappability_summary_v01.tsv"
  "${BASE}/03_kmer_mappability/phase8f_kmer_mappability_QA_v01.tsv"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar \
  --exclude="${BASE}/01_competitive_remap/00_extracted_reads/*.fastq.gz" \
  --exclude="${BASE}/01_competitive_remap/01_sam/*.sam.gz" \
  -czf "${OUT}" \
  "${BASE}/00_inputs" \
  "${BASE}/01_competitive_remap/00_extracted_reads/read_extraction_QA_v01.tsv" \
  "${BASE}/01_competitive_remap/00_extracted_reads/read_extraction_v01.log" \
  "${BASE}/02_results" \
  "${BASE}/03_kmer_mappability"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 8F result package:"
echo "${OUT}"
