#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"

PRODIGAL_DIR="${ANALYSIS_DIR}/05_mcr_extraction/01_prodigal"
MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"
OUTPUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction/02_combined_proteins"

[[ -f "${MANIFEST}" ]] || {
  echo "[ERROR] Manifest missing: ${MANIFEST}" >&2
  exit 2
}

mkdir -p "${OUTPUT_DIR}"

EXPECTED="$(( $(wc -l < "${MANIFEST}") - 1 ))"
FAA_COUNT="$(
  find "${PRODIGAL_DIR}" -maxdepth 1 -type f -name '*.faa' -size +0c | wc -l
)"
GFF_COUNT="$(
  find "${PRODIGAL_DIR}" -maxdepth 1 -type f -name '*.gff' -size +0c | wc -l
)"
GENE_FNA_COUNT="$(
  find "${PRODIGAL_DIR}" -maxdepth 1 -type f -name '*.genes.fna' -size +0c | wc -l
)"
STATUS_COUNT="$(
  find "${PRODIGAL_DIR}/status" -maxdepth 1 -type f -name '*.tsv' -size +0c \
    2>/dev/null | wc -l
)"

{
  echo -e "metric\tvalue"
  echo -e "expected_genomes\t${EXPECTED}"
  echo -e "faa_files\t${FAA_COUNT}"
  echo -e "gff_files\t${GFF_COUNT}"
  echo -e "gene_fna_files\t${GENE_FNA_COUNT}"
  echo -e "status_files\t${STATUS_COUNT}"
} > "${OUTPUT_DIR}/prodigal_completion_summary.tsv"

column -t -s $'\t' "${OUTPUT_DIR}/prodigal_completion_summary.tsv"

if [[ "${FAA_COUNT}" -ne "${EXPECTED}" \
   || "${GFF_COUNT}" -ne "${EXPECTED}" \
   || "${GENE_FNA_COUNT}" -ne "${EXPECTED}" \
   || "${STATUS_COUNT}" -ne "${EXPECTED}" ]]; then
  echo "[ERROR] Prodigal outputs are incomplete; do not continue." >&2
  exit 3
fi

TMP="${OUTPUT_DIR}/all_snapshot_v10_proteins.faa.tmp.$$"

find "${PRODIGAL_DIR}" -maxdepth 1 -type f -name '*.faa' -print0 \
  | sort -z \
  | xargs -0 cat \
  > "${TMP}"

[[ -s "${TMP}" ]] || {
  echo "[ERROR] Combined protein FASTA is empty." >&2
  rm -f "${TMP}"
  exit 4
}

mv "${TMP}" "${OUTPUT_DIR}/all_snapshot_v10_proteins.faa"

PROTEIN_COUNT="$(
  grep -c '^>' "${OUTPUT_DIR}/all_snapshot_v10_proteins.faa"
)"
echo -e "combined_protein_sequences\t${PROTEIN_COUNT}" \
  >> "${OUTPUT_DIR}/prodigal_completion_summary.tsv"

sha256sum "${OUTPUT_DIR}/all_snapshot_v10_proteins.faa" \
  > "${OUTPUT_DIR}/all_snapshot_v10_proteins.faa.sha256"

echo "[DONE] Combined proteins:"
echo "${OUTPUT_DIR}/all_snapshot_v10_proteins.faa"
