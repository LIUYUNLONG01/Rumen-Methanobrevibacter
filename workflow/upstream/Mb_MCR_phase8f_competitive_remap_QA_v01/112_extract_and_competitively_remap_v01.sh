#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:?analysis directory required}"
READ_ENV="${2:?reads environment required}"
THREADS="${3:-16}"

BAM="${ANALYSIS_DIR}/16_A_project_level_read_screen/01_runs/ERR3525315/ERR3525315.identity_filtered.sorted.bam"
PANEL="${ANALYSIS_DIR}/17_competitive_McrA_contig_QA/00_inputs/Methanobrevibacter_McrA_contig_competition_panel_v01.fna"
OUT="${ANALYSIS_DIR}/17_competitive_McrA_contig_QA/01_competitive_remap"
READ_DIR="${OUT}/00_extracted_reads"
SAM_DIR="${OUT}/01_sam"

SAMTOOLS="${READ_ENV}/bin/samtools"
MINIMAP2="${READ_ENV}/bin/minimap2"

for path in \
  "${BAM}" \
  "${PANEL}" \
  "${SAMTOOLS}" \
  "${MINIMAP2}"; do
  [[ -e "${path}" ]] || {
    echo "[ERROR] Required file missing: ${path}" >&2
    exit 2
  }
done

export PATH="${READ_ENV}/bin:${PATH:-/usr/local/bin:/usr/bin:/bin}"

mkdir -p \
  "${READ_DIR}" \
  "${SAM_DIR}"

R1="${READ_DIR}/ERR3525315_candidate_mapped_R1.fastq.gz"
R2="${READ_DIR}/ERR3525315_candidate_mapped_R2.fastq.gz"
SINGLE="${READ_DIR}/ERR3525315_candidate_mapped_single.fastq.gz"
EXTRACT_LOG="${READ_DIR}/read_extraction_v01.log"

if [[ ! -s "${R1}" \
   || ! -s "${R2}" \
   || ! -s "${SINGLE}" ]]; then
  echo "[INFO] Extracting candidate-mapped read templates from BAM."

  "${SAMTOOLS}" collate \
    -@ "${THREADS}" \
    -u \
    -O \
    "${BAM}" \
    | "${SAMTOOLS}" fastq \
        -@ "${THREADS}" \
        -n \
        -1 "${R1}" \
        -2 "${R2}" \
        -0 /dev/null \
        -s "${SINGLE}" \
        - \
        > /dev/null \
        2> "${EXTRACT_LOG}"
fi

count_fastq() {
  local path="$1"

  gzip -cd "${path}" \
    | awk 'END {print NR/4}'
}

R1_COUNT="$(count_fastq "${R1}")"
R2_COUNT="$(count_fastq "${R2}")"
SINGLE_COUNT="$(count_fastq "${SINGLE}")"

cat > "${READ_DIR}/read_extraction_QA_v01.tsv" <<EOF
metric	value
R1_reads	${R1_COUNT}
R2_reads	${R2_COUNT}
singleton_reads	${SINGLE_COUNT}
paired_templates	${R1_COUNT}
total_extracted_reads	$((R1_COUNT + R2_COUNT + SINGLE_COUNT))
EOF

PAIRED_SAM="${SAM_DIR}/ERR3525315_competitive_paired_v01.sam.gz"
SINGLE_SAM="${SAM_DIR}/ERR3525315_competitive_single_v01.sam.gz"

if [[ "${R1_COUNT}" -gt 0 \
   && ! -s "${PAIRED_SAM}" ]]; then
  echo "[INFO] Competitive remapping of paired reads."

  "${MINIMAP2}" \
    -t "${THREADS}" \
    -ax sr \
    -N 100 \
    -p 0.20 \
    --secondary=yes \
    "${PANEL}" \
    "${R1}" \
    "${R2}" \
    | gzip -c \
    > "${PAIRED_SAM}"
fi

if [[ "${SINGLE_COUNT}" -gt 0 \
   && ! -s "${SINGLE_SAM}" ]]; then
  echo "[INFO] Competitive remapping of singleton reads."

  "${MINIMAP2}" \
    -t "${THREADS}" \
    -ax sr \
    -N 100 \
    -p 0.20 \
    --secondary=yes \
    "${PANEL}" \
    "${SINGLE}" \
    | gzip -c \
    > "${SINGLE_SAM}"
fi

echo "[DONE] Candidate-mapped reads were competitively remapped."
