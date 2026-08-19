#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
READ_ENV="${2:-AUTO}"
THREADS="${3:-16}"
MIN_MAPQ="${4:-20}"
MIN_BASEQ="${5:-20}"

MANIFEST="${ANALYSIS_DIR}/15_C452A_raw_read_validation/02_mapping_inputs/C452A_exact_read_mapping_manifest_v01.tsv"
PARSER="${ANALYSIS_DIR}/90_scripts/88_parse_C452A_sam_codon_support_v01.py"
OUT_ROOT="${ANALYSIS_DIR}/15_C452A_raw_read_validation/03_mapping_results"
DOWNLOAD_ROOT="${ANALYSIS_DIR}/15_C452A_raw_read_validation/04_downloaded_reads"

[[ -s "${MANIFEST}" ]] || {
  echo "[ERROR] Mapping manifest missing or empty: ${MANIFEST}" >&2
  exit 2
}

find_tool() {
  local tool="$1"
  local requested="$2"
  local candidate

  if [[ "${requested}" != "AUTO" ]]; then
    candidate="${requested}/bin/${tool}"
    [[ -x "${candidate}" ]] || {
      echo "[ERROR] Tool missing: ${candidate}" >&2
      return 1
    }
    printf '%s\n' "${candidate}"
    return 0
  fi

  if command -v "${tool}" >/dev/null 2>&1; then
    command -v "${tool}"
    return 0
  fi

  candidate="$(
    find "${HOME}/anaconda3/envs" \
      -maxdepth 3 \
      -type f \
      -path "*/bin/${tool}" \
      -perm -u+x \
      -print \
      2>/dev/null \
      | sort \
      | head -n 1
  )"

  [[ -n "${candidate}" ]] || {
    echo "[ERROR] Could not auto-detect ${tool}." >&2
    return 1
  }

  printf '%s\n' "${candidate}"
}

MINIMAP2="$(find_tool minimap2 "${READ_ENV}")"
SAMTOOLS="$(find_tool samtools "${READ_ENV}")"
PYTHON="$(
  if [[ "${READ_ENV}" != "AUTO" ]]; then
    printf '%s\n' "${READ_ENV}/bin/python"
  else
    printf '%s\n' "${HOME}/anaconda3/envs/mb_mcr_core/bin/python"
  fi
)"

[[ -x "${PYTHON}" ]] || {
  echo "[ERROR] Python missing: ${PYTHON}" >&2
  exit 2
}
[[ -f "${PARSER}" ]] || {
  echo "[ERROR] Codon parser missing: ${PARSER}" >&2
  exit 2
}

mkdir -p "${OUT_ROOT}" "${DOWNLOAD_ROOT}"

mapfile -t ROWS < <(
  "${PYTHON}" - "${MANIFEST}" <<'PY'
import csv
import sys

path = sys.argv[1]

with open(path, "r", encoding="utf-8", newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:
        values = [
            row.get("evidence_level", ""),
            row.get("haplotype_id", ""),
            row.get("analysis_id", ""),
            row.get("run_accession", ""),
            row.get("reference_fasta", ""),
            row.get("reference_contig_id", ""),
            row.get("codon_start_1based", ""),
            row.get("codon_end_1based", ""),
            row.get("variant_genomic_codon", ""),
            row.get("canonical_genomic_codon", ""),
            row.get("fastq_ftp", ""),
            row.get("fastq_md5", ""),
            row.get("fastq_bytes", ""),
        ]

        print("\x1f".join(values))
PY
)

if [[ "${#ROWS[@]}" -eq 0 ]]; then
  echo "[DONE] No exact single-run candidate is ready for mapping."
  exit 0
fi

for packed in "${ROWS[@]}"; do
  IFS=$'\x1f' read -r \
    LEVEL HAP ANALYSIS_ID RUN REF CONTIG CODON_START CODON_END \
    VARIANT_CODON CANONICAL_CODON FASTQ_FTP FASTQ_MD5 FASTQ_BYTES \
    <<< "${packed}"

  LABEL="${LEVEL}_${HAP}_${RUN}"
  RUN_DIR="${DOWNLOAD_ROOT}/${LABEL}"
  RESULT_DIR="${OUT_ROOT}/${LABEL}"

  mkdir -p "${RUN_DIR}" "${RESULT_DIR}"

  [[ -s "${REF}" ]] || {
    echo "[ERROR] Reference missing: ${REF}" >&2
    exit 3
  }

  if [[ -z "${FASTQ_FTP}" ]]; then
    echo "[ERROR] fastq_ftp is empty for ${LABEL}." >&2
    exit 3
  fi

  IFS=';' read -r -a URLS <<< "${FASTQ_FTP}"
  IFS=';' read -r -a MD5S <<< "${FASTQ_MD5}"

  FASTQS=()

  for index in "${!URLS[@]}"; do
    URL="${URLS[$index]}"

    if [[ "${URL}" != http://* && "${URL}" != https://* && "${URL}" != ftp://* ]]; then
      URL="https://${URL}"
    fi

    FILE="${RUN_DIR}/$(basename "${URL%%\?*}")"
    EXPECTED_MD5="${MD5S[$index]:-}"

    if [[ ! -s "${FILE}" ]]; then
      echo "[INFO] Downloading ${URL}"
      curl \
        --location \
        --fail \
        --retry 20 \
        --retry-all-errors \
        --continue-at - \
        --output "${FILE}" \
        "${URL}"
    fi

    if [[ -n "${EXPECTED_MD5}" ]]; then
      OBSERVED_MD5="$(md5sum "${FILE}" | awk '{print $1}')"

      [[ "${OBSERVED_MD5}" == "${EXPECTED_MD5}" ]] || {
        echo "[ERROR] MD5 mismatch: ${FILE}" >&2
        exit 4
      }
    fi

    FASTQS+=("${FILE}")
  done

  BAM="${RESULT_DIR}/${LABEL}.sorted.bam"

  if [[ ! -s "${BAM}" ]]; then
    if [[ "${#FASTQS[@]}" -eq 2 ]]; then
      "${MINIMAP2}" \
        -t "${THREADS}" \
        -ax sr \
        "${REF}" \
        "${FASTQS[0]}" \
        "${FASTQS[1]}" \
        | "${SAMTOOLS}" sort \
            -@ "${THREADS}" \
            -o "${BAM}" -
    elif [[ "${#FASTQS[@]}" -eq 1 ]]; then
      "${MINIMAP2}" \
        -t "${THREADS}" \
        -ax sr \
        "${REF}" \
        "${FASTQS[0]}" \
        | "${SAMTOOLS}" sort \
            -@ "${THREADS}" \
            -o "${BAM}" -
    else
      echo "[ERROR] Expected one or two FASTQ files; observed ${#FASTQS[@]}" >&2
      exit 4
    fi
  fi

  "${SAMTOOLS}" index "${BAM}"

  REGION="${CONTIG}:$((CODON_START-50))-$((CODON_END+50))"
  SAM="${RESULT_DIR}/${LABEL}.focal.sam"

  "${SAMTOOLS}" view \
    -h \
    -F 3844 \
    -q "${MIN_MAPQ}" \
    "${BAM}" \
    "${REGION}" \
    > "${SAM}"

  "${PYTHON}" \
    "${PARSER}" \
    --sam "${SAM}" \
    --output-prefix "${RESULT_DIR}/${LABEL}.codon_support" \
    --contig "${CONTIG}" \
    --codon-start "${CODON_START}" \
    --codon-end "${CODON_END}" \
    --variant-codon "${VARIANT_CODON}" \
    --canonical-codon "${CANONICAL_CODON}" \
    --minimum-base-quality "${MIN_BASEQ}"

  "${SAMTOOLS}" depth \
    -aa \
    -q "${MIN_MAPQ}" \
    -Q "${MIN_BASEQ}" \
    -r "${CONTIG}:${CODON_START}-${CODON_END}" \
    "${BAM}" \
    > "${RESULT_DIR}/${LABEL}.codon_depth.tsv"

  echo "[DONE] Raw-read codon validation: ${LABEL}"
done
