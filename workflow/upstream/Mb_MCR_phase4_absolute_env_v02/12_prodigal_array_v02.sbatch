#!/usr/bin/env bash
#SBATCH --job-name=mb_mcr_prodigal
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err

set -Eeuo pipefail

ANALYSIS_DIR="${ANALYSIS_DIR:?ANALYSIS_DIR is required}"
ENV_PREFIX="${ENV_PREFIX:-${HOME}/anaconda3/envs/mb_mcr_core}"
PRODIGAL_EXE="${ENV_PREFIX}/bin/prodigal"

MANIFEST="${ANALYSIS_DIR}/01_manifest/MCR_input_manifest_snapshot_v10_v01.tsv"
OUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction/01_prodigal"
STATUS_DIR="${OUT_DIR}/status"
TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"

[[ -x "${PRODIGAL_EXE}" ]] || {
  echo "[ERROR] Prodigal executable missing: ${PRODIGAL_EXE}" >&2
  exit 2
}
[[ -f "${MANIFEST}" ]] || {
  echo "[ERROR] Manifest missing: ${MANIFEST}" >&2
  exit 2
}

mkdir -p "${OUT_DIR}" "${STATUS_DIR}"

line="$(
  awk -F '\t' -v n="$((TASK_ID + 1))" '
    NR == 1 {
      for (i = 1; i <= NF; i++) header[$i] = i
      next
    }
    NR == n {
      print $header["analysis_id"] "\t" $header["analysis_symlink_fasta"]
      exit
    }
  ' "${MANIFEST}"
)"

[[ -n "${line}" ]] || {
  echo "[ERROR] Could not read manifest row for task ${TASK_ID}" >&2
  exit 2
}

IFS=$'\t' read -r ANALYSIS_ID INPUT_FASTA <<< "${line}"

[[ -s "${INPUT_FASTA}" ]] || {
  echo "[ERROR] Input FASTA missing or empty: ${INPUT_FASTA}" >&2
  exit 2
}

FAA="${OUT_DIR}/${ANALYSIS_ID}.faa"
GENE_FNA="${OUT_DIR}/${ANALYSIS_ID}.genes.fna"
GFF="${OUT_DIR}/${ANALYSIS_ID}.gff"

SCRATCH_ROOT="${SLURM_TMPDIR:-/tmp/${USER}}"
mkdir -p "${SCRATCH_ROOT}"
NORMALIZED="${SCRATCH_ROOT}/${ANALYSIS_ID}.${SLURM_JOB_ID}.${TASK_ID}.normalized.fna"
TMP_FAA="${FAA}.tmp.${SLURM_JOB_ID}.${TASK_ID}"
TMP_GENE_FNA="${GENE_FNA}.tmp.${SLURM_JOB_ID}.${TASK_ID}"
TMP_GFF="${GFF}.tmp.${SLURM_JOB_ID}.${TASK_ID}"

cleanup() {
  rm -f "${NORMALIZED}" "${TMP_FAA}" "${TMP_GENE_FNA}" "${TMP_GFF}"
}
trap cleanup EXIT

if [[ -s "${FAA}" && -s "${GENE_FNA}" && -s "${GFF}" ]]; then
  echo -e "${ANALYSIS_ID}\tSKIPPED_COMPLETE\t${FAA}" \
    > "${STATUS_DIR}/${ANALYSIS_ID}.tsv"
  exit 0
fi

awk -v prefix="${ANALYSIS_ID}" '
  /^>/ {
    sub(/^>/, ">" prefix "|")
    print
    next
  }
  { print }
' "${INPUT_FASTA}" > "${NORMALIZED}"

"${PRODIGAL_EXE}" \
  -i "${NORMALIZED}" \
  -a "${TMP_FAA}" \
  -d "${TMP_GENE_FNA}" \
  -o "${TMP_GFF}" \
  -f gff \
  -p meta \
  -g 11 \
  -q

[[ -s "${TMP_FAA}" ]] || {
  echo "[ERROR] Empty protein output: ${ANALYSIS_ID}" >&2
  exit 3
}
[[ -s "${TMP_GENE_FNA}" ]] || {
  echo "[ERROR] Empty nucleotide CDS output: ${ANALYSIS_ID}" >&2
  exit 3
}
[[ -s "${TMP_GFF}" ]] || {
  echo "[ERROR] Empty GFF output: ${ANALYSIS_ID}" >&2
  exit 3
}

mv "${TMP_FAA}" "${FAA}"
mv "${TMP_GENE_FNA}" "${GENE_FNA}"
mv "${TMP_GFF}" "${GFF}"

echo -e "${ANALYSIS_ID}\tCOMPLETE\t${FAA}" \
  > "${STATUS_DIR}/${ANALYSIS_ID}.tsv"

trap - EXIT
rm -f "${NORMALIZED}"
