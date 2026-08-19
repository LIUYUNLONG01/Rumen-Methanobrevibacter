#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10b_orthogroups_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/04_orthogroups"

REQUIRED=(
  "${BASE}/00_input_QA/phase10b_orthofinder_input_QA_v01.tsv"
  "${BASE}/00_input_QA/orthofinder_input_manifest_v01.tsv"
  "${BASE}/00_input_QA/short_proteins_lt50aa_registry_v01.tsv.gz"
  "${BASE}/00_input_QA/protein_length_handling_v01.md"
  "${BASE}/01_orthofinder_key_outputs/Orthogroups_v01.tsv"
  "${BASE}/01_orthofinder_key_outputs/Orthogroups_GeneCount_v01.tsv"
  "${BASE}/02_family_matrices/R447_family_gene_count_matrix_v01.tsv.gz"
  "${BASE}/02_family_matrices/R447_family_presence_absence_matrix_v01.tsv.gz"
  "${BASE}/02_family_matrices/R146_all_member_cluster_collapsed_presence_v01.tsv.gz"
  "${BASE}/02_family_matrices/R85_HQMQ_cluster_collapsed_presence_v01.tsv.gz"
  "${BASE}/02_family_matrices/protein_to_family_map_v01.tsv.gz"
  "${BASE}/03_summary/orthogroup_family_summary_v01.tsv.gz"
  "${BASE}/03_summary/per_genome_orthogroup_assignment_v01.tsv"
  "${BASE}/03_summary/descriptive_family_class_counts_by_cohort_v01.tsv"
  "${BASE}/03_summary/phase10b_orthogroup_QA_v01.tsv"
  "${BASE}/03_summary/phase10b_expected_checks_v01.tsv"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" \
  "${BASE}/00_input_QA" \
  "${BASE}/01_orthofinder_key_outputs" \
  "${BASE}/02_family_matrices" \
  "${BASE}/03_summary"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10B package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10B package:"
echo "${OUT}"
