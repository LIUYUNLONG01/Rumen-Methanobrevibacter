#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ROOT="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids"
PRODIGAL="${ROOT}/01_prodigal"
OUT="${ROOT}/02_combined_proteins"
TMPDIR="${ROOT}/00_tmp/protein_id_sort"
EXPECTED=1119

mkdir -p "${OUT}" "${TMPDIR}"

FAA_COUNT="$(
  find "${PRODIGAL}" -maxdepth 1 -type f -name '*.faa' -size +0c | wc -l
)"
[[ "${FAA_COUNT}" -eq "${EXPECTED}" ]] || {
  echo "[ERROR] Expected ${EXPECTED} FAA files; observed ${FAA_COUNT}" >&2
  exit 2
}

FINAL="${OUT}/all_snapshot_v10_unique_proteins.faa"

if [[ ! -s "${FINAL}" ]]; then
  TMP="${FINAL}.tmp.$$"
  find "${PRODIGAL}" -maxdepth 1 -type f -name '*.faa' -print0 \
    | sort -z \
    | xargs -0 cat > "${TMP}"
  mv "${TMP}" "${FINAL}"
fi

IDS="${OUT}/all_snapshot_v10_unique_protein_ids.txt"
DUPS="${OUT}/duplicate_protein_ids.tsv"

awk '
  /^>/ {
    sub(/^>/,"")
    split($0,a,/ /)
    print a[1]
  }
' "${FINAL}" > "${IDS}"

LC_ALL=C sort -T "${TMPDIR}" -S 25% "${IDS}" \
  | uniq -d > "${DUPS}"

PROTEINS="$(wc -l < "${IDS}")"
UNIQUE="$(LC_ALL=C sort -T "${TMPDIR}" -S 25% -u "${IDS}" | wc -l)"
DUPLICATES="$(wc -l < "${DUPS}")"

{
  echo -e "metric\tvalue"
  echo -e "expected_genomes\t${EXPECTED}"
  echo -e "faa_files\t${FAA_COUNT}"
  echo -e "protein_sequences\t${PROTEINS}"
  echo -e "unique_protein_ids\t${UNIQUE}"
  echo -e "duplicated_protein_ids\t${DUPLICATES}"
} > "${OUT}/unique_protein_collection_summary.tsv"

column -t -s $'\t' "${OUT}/unique_protein_collection_summary.tsv"

[[ "${PROTEINS}" -eq "${UNIQUE}" && "${DUPLICATES}" -eq 0 ]] || {
  echo "[ERROR] Protein IDs are not globally unique." >&2
  exit 3
}

sha256sum "${FINAL}" > "${FINAL}.sha256"
rm -f "${IDS}"

echo "[DONE] Globally unique protein FASTA is ready."
