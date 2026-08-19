#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
DB_ROOT="${3:-${HOME}/liuyunlong/databases/mb_mcr_annotation_v01}"
THREADS="${4:-8}"

EXEC_ANNOTATION="${ENV_PREFIX}/bin/exec_annotation"
HMMSCAN="${ENV_PREFIX}/bin/hmmscan"
DIAMOND="${ENV_PREFIX}/bin/diamond"
PYTHON="${ENV_PREFIX}/bin/python"

INPUT="${ANALYSIS_DIR}/20_rumen_pangenome/07_MCR_candidate_neighborhoods/04_sequences/candidate_family_representatives_v01.faa"
PARSER="${ANALYSIS_DIR}/90_scripts/147_parse_phase10f_candidate_annotations_v01.py"
PACKAGE="${ANALYSIS_DIR}/90_scripts/148_package_phase10f_candidate_annotation_v01.sh"

KOFAM="${DB_ROOT}/01_kofam_2026-05-01"
PFAM="${DB_ROOT}/02_pfam_current"
SWISSPROT="${DB_ROOT}/03_uniprot_swissprot_current"

OUT="${ANALYSIS_DIR}/20_rumen_pangenome/08_candidate_functional_annotation"
RAW="${OUT}/01_raw"
TMP="${OUT}/00_tmp"
VERSION="${OUT}/00_environment"

for path in \
  "${EXEC_ANNOTATION}" \
  "${HMMSCAN}" \
  "${DIAMOND}" \
  "${PYTHON}" \
  "${INPUT}" \
  "${PARSER}" \
  "${PACKAGE}" \
  "${DB_ROOT}/DATABASES_READY_v01" \
  "${KOFAM}/profiles/prokaryote.hal" \
  "${KOFAM}/ko_list" \
  "${PFAM}/Pfam-A.hmm.h3p" \
  "${SWISSPROT}/uniprot_sprot.dmnd"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required input missing: ${path}" >&2
    exit 2
  }
done

mkdir -p \
  "${RAW}" \
  "${TMP}/kofam" \
  "${VERSION}"

export PATH="${ENV_PREFIX}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"
export PYTHONNOUSERSITE=1

echo "[STEP 1/5] Recording environment and database versions."

"${ENV_PREFIX}/bin/conda" list \
  > "${VERSION}/conda_list_phase10f_v01.tsv" \
  2>/dev/null || true

cp \
  "${DB_ROOT}/04_manifest/database_versions_v01.tsv" \
  "${VERSION}/database_versions_v01.tsv"

cp \
  "${DB_ROOT}/04_manifest/downloaded_database_SHA256_v01.txt" \
  "${VERSION}/downloaded_database_SHA256_v01.txt"

echo "[STEP 2/5] KOfam threshold-based annotation."

if [[ ! -s "${RAW}/kofam_detail_v01.tsv" ]]; then
  "${EXEC_ANNOTATION}" \
    -o "${RAW}/kofam_detail_v01.tsv" \
    -p "${KOFAM}/profiles/prokaryote.hal" \
    -k "${KOFAM}/ko_list" \
    --cpu "${THREADS}" \
    --tmp-dir "${TMP}/kofam" \
    --format detail-tsv \
    --report-unannotated \
    "${INPUT}"
fi

echo "[STEP 3/5] Pfam domain annotation."

if [[ ! -s "${RAW}/pfam_domtblout_v01.tsv" ]]; then
  "${HMMSCAN}" \
    --cpu "${THREADS}" \
    --cut_ga \
    --noali \
    --domtblout "${RAW}/pfam_domtblout_v01.tsv" \
    "${PFAM}/Pfam-A.hmm" \
    "${INPUT}" \
    > "${RAW}/pfam_hmmscan_v01.log"
fi

echo "[STEP 4/5] Reviewed Swiss-Prot homology search."

if [[ ! -s "${RAW}/swissprot_hits_v01.tsv" ]]; then
  "${DIAMOND}" blastp \
    --db "${SWISSPROT}/uniprot_sprot" \
    --query "${INPUT}" \
    --out "${RAW}/swissprot_hits_v01.tsv" \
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

echo "[STEP 5/5] Integrating annotations and packaging."

"${PYTHON}" \
  "${PARSER}" \
  --analysis-dir "${ANALYSIS_DIR}" \
  --annotation-root "${OUT}"

bash \
  "${PACKAGE}" \
  "${ANALYSIS_DIR}"

echo "[DONE] Phase 10F candidate annotation completed."
