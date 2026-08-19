#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_quality}"
DB_ROOT_OR_FILE="${3:-${HOME}/liuyunlong/databases/checkm2_v1.1.0}"
THREADS="${4:-16}"
MEMORY_MODE="${5:-normal}"

CHECKM2="${ENV_PREFIX}/bin/checkm2"
INPUT_DIR="${ANALYSIS_DIR}/05_mcr_extraction_v2_unique_ids/01_prodigal"
OUT_DIR="${ANALYSIS_DIR}/08_quality_taxonomy/01_checkm2_all1119"
QUALITY_REPORT="${OUT_DIR}/quality_report.tsv"
LOG_META="${OUT_DIR}/checkm2_run_metadata.tsv"

[[ -x "${CHECKM2}" ]] || {
  echo "[ERROR] CheckM2 missing: ${CHECKM2}" >&2
  exit 2
}
[[ -d "${INPUT_DIR}" ]] || {
  echo "[ERROR] Unique-ID protein directory missing: ${INPUT_DIR}" >&2
  exit 2
}
[[ "${THREADS}" =~ ^[0-9]+$ ]] && [[ "${THREADS}" -ge 1 ]] || {
  echo "[ERROR] THREADS must be a positive integer." >&2
  exit 2
}

FAA_COUNT="$(
  find "${INPUT_DIR}" -maxdepth 1 -type f -name '*.faa' -size +0c \
    | wc -l
)"

[[ "${FAA_COUNT}" -eq 1119 ]] || {
  echo "[ERROR] Expected 1119 FAA files; observed ${FAA_COUNT}" >&2
  exit 3
}

if [[ -f "${DB_ROOT_OR_FILE}" ]]; then
  DB_FILE="${DB_ROOT_OR_FILE}"
else
  DB_FILE="$(
    find "${DB_ROOT_OR_FILE}" -type f -name 'uniref100.KO.1.dmnd' \
      -size +0c -print -quit 2>/dev/null || true
  )"
fi

[[ -n "${DB_FILE:-}" && -s "${DB_FILE}" ]] || {
  echo "[ERROR] CheckM2 database not found: ${DB_ROOT_OR_FILE}" >&2
  exit 3
}

quality_rows() {
  if [[ ! -s "${QUALITY_REPORT}" ]]; then
    echo 0
    return
  fi
  awk 'END {print NR > 0 ? NR-1 : 0}' "${QUALITY_REPORT}"
}

if [[ "$(quality_rows)" -eq 1119 ]]; then
  echo "[INFO] Reusing complete CheckM2 report: ${QUALITY_REPORT}"
  exit 0
fi

if [[ -d "${OUT_DIR}" ]]; then
  BACKUP="${OUT_DIR}_incomplete_$(date -u +%Y%m%dT%H%M%SZ)"
  echo "[INFO] Moving incomplete output to: ${BACKUP}"
  mv "${OUT_DIR}" "${BACKUP}"
fi

mkdir -p "${OUT_DIR}"

ARGS=(
  predict
  --threads "${THREADS}"
  --input "${INPUT_DIR}"
  --output-directory "${OUT_DIR}"
  --genes
  --extension faa
  --database_path "${DB_FILE}"
)

if [[ "${MEMORY_MODE}" == "lowmem" ]]; then
  ARGS+=(--lowmem)
elif [[ "${MEMORY_MODE}" != "normal" ]]; then
  echo "[ERROR] MEMORY_MODE must be normal or lowmem." >&2
  exit 2
fi

{
  echo -e "field\tvalue"
  echo -e "input_directory\t${INPUT_DIR}"
  echo -e "input_faa_files\t${FAA_COUNT}"
  echo -e "output_directory\t${OUT_DIR}"
  echo -e "database_file\t${DB_FILE}"
  echo -e "threads\t${THREADS}"
  echo -e "memory_mode\t${MEMORY_MODE}"
  echo -e "started_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${LOG_META}"

"${CHECKM2}" "${ARGS[@]}"

[[ -s "${QUALITY_REPORT}" ]] || {
  echo "[ERROR] CheckM2 quality report was not generated." >&2
  exit 4
}

ROWS="$(quality_rows)"
echo -e "quality_report_rows\t${ROWS}" >> "${LOG_META}"
echo -e "completed_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "${LOG_META}"

[[ "${ROWS}" -eq 1119 ]] || {
  echo "[ERROR] Expected 1119 quality rows; observed ${ROWS}" >&2
  exit 5
}

echo "[DONE] CheckM2 completed for all 1119 genomes."
