#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ANNOTATION_ENV="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
PHYLO_ENV="${3:-${HOME}/anaconda3/envs/mb_mcr_phylo}"
DB_ROOT="${4:-${HOME}/liuyunlong/databases/mb_mcr_annotation_v01}"
THREADS="${5:-16}"
PERMUTATIONS="${6:-10000}"
SEED="${7:-20260729}"

PYTHON="${ANNOTATION_ENV}/bin/python"
PREPARE="${ANALYSIS_DIR}/90_scripts/149_prepare_phase10g_HypA_MCRII_module_v01.py"
INTEGRATE="${ANALYSIS_DIR}/90_scripts/151_integrate_phase10g_HypA_MCRII_module_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/152_package_phase10g_HypA_MCRII_module_v01.sh"

HMMSCAN="${ANNOTATION_ENV}/bin/hmmscan"
HMMPRESS="${ANNOTATION_ENV}/bin/hmmpress"
EXEC_ANNOTATION="${ANNOTATION_ENV}/bin/exec_annotation"
DIAMOND="${ANNOTATION_ENV}/bin/diamond"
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

BASE="${ANALYSIS_DIR}/20_rumen_pangenome/09_HypA_MCRII_module"
INPUT="${BASE}/01_inputs"
TMP="${BASE}/00_tmp"
TARGETED="${BASE}/02_targeted_hydrogenase_scan"
NEIGHBOR="${BASE}/03_neighborhood_annotation"
PHYLO="${BASE}/04_phylogeny"

KOFAM="${DB_ROOT}/01_kofam_2026-05-01"
PFAM="${DB_ROOT}/02_pfam_current"
SWISSPROT="${DB_ROOT}/03_uniprot_swissprot_current"

for path in \
  "${PYTHON}" \
  "${PREPARE}" \
  "${INTEGRATE}" \
  "${PACKAGE}" \
  "${HMMSCAN}" \
  "${HMMPRESS}" \
  "${EXEC_ANNOTATION}" \
  "${DIAMOND}" \
  "${MAFFT}" \
  "${KOFAM}/profiles/prokaryote.hal" \
  "${KOFAM}/ko_list" \
  "${PFAM}/Pfam-A.hmm.h3p" \
  "${SWISSPROT}/uniprot_sprot.dmnd"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

[[ -n "${IQTREE}" ]] || {
  echo "[ERROR] IQ-TREE was not found in ${PHYLO_ENV}" >&2
  exit 2
}

mkdir -p \
  "${TARGETED}/00_raw" \
  "${TARGETED}/01_parsed" \
  "${NEIGHBOR}/00_raw" \
  "${NEIGHBOR}/01_parsed" \
  "${TMP}/neighborhood_kofam" \
  "${PHYLO}"

export PATH="${ANNOTATION_ENV}/bin:${PHYLO_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/7] Preparing HypA-MCRII inputs and targeted KOfam profiles."

"${PYTHON}" \
  "${PREPARE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --db-root "${DB_ROOT}"

HMM="${TMP}/selected_hydrogenase_methanogenesis_KOfam_v01.hmm"
R447_FASTA="${TMP}/R447_ALL_TARGET_all_proteins_v01.faa"
NEIGHBOR_FASTA="${INPUT}/MCRII_HypA_8_neighborhood_proteins_v01.faa"

echo "[STEP 2/7] Pressing the selected KOfam HMM database."

if [[ ! -s "${HMM}.h3p" ]]; then
  "${HMMPRESS}" -f "${HMM}"
fi

echo "[STEP 3/7] Scanning all 701,799 proteins for targeted hydrogenase/methanogenesis KOs."

if [[ ! -s "${TARGETED}/00_raw/targeted_KOfam_tblout_v01.tsv" ]]; then
  "${HMMSCAN}" \
    --cpu "${THREADS}" \
    --noali \
    --tblout "${TARGETED}/00_raw/targeted_KOfam_tblout_v01.tsv" \
    --domtblout "${TARGETED}/00_raw/targeted_KOfam_domtblout_v01.tsv" \
    "${HMM}" \
    "${R447_FASTA}" \
    > "${TARGETED}/00_raw/targeted_KOfam_hmmscan_v01.log"
fi

echo "[STEP 4/7] Annotating the eight representative MCRII-HypA neighborhoods."

if [[ ! -s "${NEIGHBOR}/00_raw/neighborhood_kofam_detail_v01.tsv" ]]; then
  "${EXEC_ANNOTATION}" \
    -o "${NEIGHBOR}/00_raw/neighborhood_kofam_detail_v01.tsv" \
    -p "${KOFAM}/profiles/prokaryote.hal" \
    -k "${KOFAM}/ko_list" \
    --cpu "${THREADS}" \
    --tmp-dir "${TMP}/neighborhood_kofam" \
    --format detail-tsv \
    --report-unannotated \
    "${NEIGHBOR_FASTA}"
fi

if [[ ! -s "${NEIGHBOR}/00_raw/neighborhood_pfam_domtblout_v01.tsv" ]]; then
  "${HMMSCAN}" \
    --cpu "${THREADS}" \
    --cut_ga \
    --noali \
    --domtblout "${NEIGHBOR}/00_raw/neighborhood_pfam_domtblout_v01.tsv" \
    "${PFAM}/Pfam-A.hmm" \
    "${NEIGHBOR_FASTA}" \
    > "${NEIGHBOR}/00_raw/neighborhood_pfam_hmmscan_v01.log"
fi

if [[ ! -s "${NEIGHBOR}/00_raw/neighborhood_swissprot_hits_v01.tsv" ]]; then
  "${DIAMOND}" blastp \
    --db "${SWISSPROT}/uniprot_sprot" \
    --query "${NEIGHBOR_FASTA}" \
    --out "${NEIGHBOR}/00_raw/neighborhood_swissprot_hits_v01.tsv" \
    --outfmt 6 \
      qseqid \
      sseqid \
      pident \
      length \
      qlen \
      slen \
      evalue \
      bitscore \
      qcovhsp \
      stitle \
    --max-target-seqs 10 \
    --evalue 1e-5 \
    --query-cover 30 \
    --subject-cover 30 \
    --threads "${THREADS}"
fi

echo "[STEP 5/7] Building HypA and matched MCRII-McrA alignments and trees."

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${INPUT}/OG0002535_haplotype_sequences_v01.faa" \
  > "${PHYLO}/OG0002535_haplotype_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${INPUT}/MCRII_McrA_exact_haplotype_sequences_v01.faa" \
  > "${PHYLO}/MCRII_McrA_exact_haplotype_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${INPUT}/OG0002535_cluster_representatives_v01.faa" \
  > "${PHYLO}/OG0002535_cluster_alignment_v01.faa"

"${MAFFT}" \
  --localpair \
  --maxiterate 1000 \
  --thread "${THREADS}" \
  "${INPUT}/MCRII_McrA_cluster_representatives_v01.faa" \
  > "${PHYLO}/MCRII_McrA_cluster_alignment_v01.faa"

if [[ ! -s "${PHYLO}/OG0002535_haplotype_tree_v01.treefile" ]]; then
  "${IQTREE}" \
    -s "${PHYLO}/OG0002535_haplotype_alignment_v01.faa" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -T AUTO \
    --prefix "${PHYLO}/OG0002535_haplotype_tree_v01"
fi

if [[ ! -s "${PHYLO}/MCRII_McrA_haplotype_tree_v01.treefile" ]]; then
  "${IQTREE}" \
    -s "${PHYLO}/MCRII_McrA_exact_haplotype_alignment_v01.faa" \
    -m MFP \
    -B 1000 \
    --alrt 1000 \
    -T AUTO \
    --prefix "${PHYLO}/MCRII_McrA_haplotype_tree_v01"
fi

echo "[STEP 6/7] Integrating module enrichment, synteny and coevolution statistics."

"${PYTHON}" \
  "${INTEGRATE}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --permutations "${PERMUTATIONS}" \
  --seed "${SEED}"

echo "[STEP 7/7] Packaging Phase 10G outputs."

bash "${PACKAGE}" "${ANALYSIS_DIR}"

echo "[DONE] Phase 10G completed."
