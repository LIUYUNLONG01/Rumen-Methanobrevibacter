#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
THREADS="${4:-16}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/171_prepare_phase10k_HypA_recruitment_junction_v01.py"
INTEGRATE="${ANALYSIS_DIR}/90_scripts/173_integrate_phase10k_HypA_recruitment_junction_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/174_package_phase10k_HypA_recruitment_junction_v01.sh"
MAFFT="${PHYLO_ENV}/bin/mafft"

IQTREE=""
for candidate in \
  "${PHYLO_ENV}/bin/iqtree2" \
  "${PHYLO_ENV}/bin/iqtree3" \
  "${PHYLO_ENV}/bin/iqtree"; do
  if [[ -x "${candidate}" ]]; then
    IQTREE="${candidate}"
    break
  fi
done

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/13_HypA_recruitment_junction"
PHYLO="${BASE}/04_phylogeny"
NUC="${BASE}/03_nucleotide_sequences"

for path in \
  "${PYTHON}" \
  "${PREPARE}" \
  "${INTEGRATE}" \
  "${PACKAGE}" \
  "${MAFFT}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

[[ -n "${IQTREE}" ]] || {
  echo "[ERROR] IQ-TREE was not found in ${PHYLO_ENV}" >&2
  exit 2
}

mkdir -p "${PHYLO}"
export PATH="${ANNOTATION_ENV}/bin:${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/6] Preparing recipient contexts and nucleotide junctions."
"${PYTHON}" "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --context-flank-genes 5 \
  --nonlinked-flank-bp 2000

echo "[STEP 2/6] Aligning linked coding, junction and full-segment sequences."
for sequence in \
  triple_concat_cds \
  triple_HypA_intergenic \
  HypA_cds \
  HypA_mcrB_intergenic \
  mcrB_cds \
  full_linked_segment; do
  "${MAFFT}" \
    --auto \
    --thread "${THREADS}" \
    "${PHYLO}/linked_8_${sequence}_v01.fna" \
    > "${PHYLO}/linked_8_${sequence}_alignment_v01.fna"
done

"${MAFFT}" \
  --auto \
  --thread "${THREADS}" \
  "${NUC}/OG0001650_5prime_sites_linked8_control30_v01.fna" \
  > "${BASE}/02_recipient_context/OG0001650_5prime_sites_linked8_control30_alignment_v01.fna"

echo "[STEP 3/6] Building nucleotide trees across the inferred recombination boundary."
run_tree() {
  local alignment="$1"
  local prefix="$2"
  if [[ ! -s "${prefix}.treefile" ]]; then
    "${IQTREE}" \
      -s "${alignment}" \
      -m MFP \
      -B 1000 \
      --alrt 1000 \
      -T AUTO \
      --prefix "${prefix}"
  fi
}

for sequence in \
  triple_concat_cds \
  triple_HypA_intergenic \
  HypA_cds \
  HypA_mcrB_intergenic \
  mcrB_cds; do
  run_tree \
    "${PHYLO}/linked_8_${sequence}_alignment_v01.fna" \
    "${PHYLO}/linked_8_${sequence}_tree_v01"
done

echo "[STEP 4/6] Integrating junction affinity, context diversity and motif enrichment."
"${PYTHON}" "${INTEGRATE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --kmer-min 6 \
  --kmer-max 10

echo "[STEP 5/6] Verifying Phase 10K outputs."
for path in \
  "${BASE}/00_QA/phase10k_HypA_recruitment_junction_QA_v01.tsv" \
  "${BASE}/05_junction_analysis/junction_tree_congruence_v01.tsv" \
  "${BASE}/05_junction_analysis/linked_vs_control_kmer_enrichment_v01.tsv.gz" \
  "${BASE}/06_summary/phase10k_key_findings_v01.tsv"; do
  [[ -s "${path}" ]] || {
    echo "[ERROR] Expected output missing: ${path}" >&2
    exit 3
  }
done

echo "[STEP 6/6] Packaging Phase 10K outputs."
bash "${PACKAGE}" "${ANALYSIS_DIR}"

echo "[DONE] Phase 10K completed."
