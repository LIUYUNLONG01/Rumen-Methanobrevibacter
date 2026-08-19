#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10e_candidate_neighborhoods_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/07_MCR_candidate_neighborhoods"

REQUIRED=(
  "${BASE}/00_QA/phase10e_candidate_neighborhood_QA_v01.tsv"
  "${BASE}/00_QA/phase10e_expected_checks_v01.tsv"
  "${BASE}/01_family_instances/candidate_protein_MCR_linkage_instances_v01.tsv.gz"
  "${BASE}/01_family_instances/candidate_family_cluster_linkage_v01.tsv"
  "${BASE}/02_MCR_neighborhoods/MCR_locus_plusminus20kb_gene_neighborhoods_v01.tsv.gz"
  "${BASE}/02_MCR_neighborhoods/target_MCR_locus_registry_v01.tsv"
  "${BASE}/02_MCR_neighborhoods/MCR_locus_synteny_signatures_v01.tsv"
  "${BASE}/03_candidate_prioritization/candidate_family_registry_v01.tsv"
  "${BASE}/03_candidate_prioritization/candidate_family_physical_linkage_summary_v01.tsv"
  "${BASE}/03_candidate_prioritization/linkage_class_counts_v01.tsv"
  "${BASE}/04_sequences/candidate_family_all_proteins_v01.faa.gz"
  "${BASE}/04_sequences/candidate_family_representatives_v01.faa"
  "${BASE}/04_sequences/formal_candidate_family_representatives_v01.faa"
  "${BASE}/05_annotation_manifest/candidate_family_annotation_manifest_v01.tsv"
  "${BASE}/05_annotation_manifest/functional_annotation_plan_v01.md"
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
  echo "[ERROR] Phase 10E package creation failed: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 10E package:"
echo "${OUT}"
