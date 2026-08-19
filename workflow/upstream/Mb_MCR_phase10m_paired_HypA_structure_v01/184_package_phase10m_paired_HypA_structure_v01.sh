#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase10m_paired_HypA_structure_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

BASE="20_rumen_pangenome/15_paired_HypA_structure"

REQUIRED=(
  "${BASE}/00_QA/phase10m_input_QA_v01.tsv"
  "${BASE}/00_QA/phase10m_input_expected_checks_v01.tsv"
  "${BASE}/00_QA/phase10m_structure_analysis_QA_v01.tsv"
  "${BASE}/00_QA/phase10m_structure_expected_checks_v01.tsv"
  "${BASE}/01_inputs/paired_16_genome_HypA_registry_v01.tsv"
  "${BASE}/01_inputs/paired_HypA_15_structure_query_registry_v01.tsv"
  "${BASE}/01_inputs/paired_HypA_15_unique_haplotypes_colabfold_v01.faa"
  "${BASE}/01_inputs/HypA_structure_figure_reference_pair_v01.tsv"
  "${BASE}/01_inputs/linked_HypA_experimental_candidate_ranking_v01.tsv"
  "${BASE}/01_inputs/unlinked_MCRII_experimental_controls_v01.tsv"
  "${BASE}/02_sequence_analysis/paired_HypA_15_unique_haplotypes_alignment_v01.faa"
  "${BASE}/02_sequence_analysis/paired_32_same_genome_HypA_alignment_v01.faa"
  "${BASE}/04_structure_analysis/HypA_structure_model_QA_and_metal_geometry_v01.tsv"
  "${BASE}/04_structure_analysis/HypA_paralog_structure_feature_summary_v01.tsv"
  "${BASE}/04_structure_analysis/HypA_pairwise_structure_RMSD_v01.tsv"
  "${BASE}/04_structure_analysis/HypA_structure_RMSD_summary_v01.tsv"
  "${BASE}/04_structure_analysis/same_genome_canonical_linked_structure_pairs_v01.tsv"
  "${BASE}/04_structure_analysis/paired_fixed_amino_acid_shifts_v01.tsv"
  "${BASE}/04_structure_analysis/render_reference_canonical_linked_HypA_v01.pml"
  "${BASE}/05_summary/phase10m_key_findings_v01.tsv"
  "${BASE}/05_summary/phase10m_interpretation_framework_v01.md"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

MODEL_COUNT="$(
  find \
    "${BASE}/04_structure_analysis/selected_rank1_models" \
    -maxdepth 1 \
    -type f \
    -name '*_rank1.pdb' \
    | wc -l
)"

[[ "${MODEL_COUNT}" -eq 15 ]] || {
  echo "[ERROR] Expected 15 selected rank-1 PDBs; found ${MODEL_COUNT}" >&2
  exit 3
}

mkdir -p "00_docs"

tar -czf "${OUT}" \
  "${BASE}/00_QA" \
  "${BASE}/01_inputs" \
  "${BASE}/02_sequence_analysis" \
  "${BASE}/04_structure_analysis" \
  "${BASE}/05_summary"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Phase 10M package creation failed: ${OUT}" >&2
  exit 4
}

echo "[DONE] Phase 10M package:"
echo "${OUT}"
