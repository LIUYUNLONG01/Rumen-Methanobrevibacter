#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase8e_exact_read_validation_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

RESULT_DIR="15_C452A_raw_read_validation"

REQUIRED=(
  "${RESULT_DIR}/01_manifest/C452A_authoritative_assembly_crosswalk_v01.tsv"
  "${RESULT_DIR}/01_manifest/C452A_exact_local_metadata_hits_v01.tsv"
  "${RESULT_DIR}/01_manifest/C452A_exact_read_link_resolution_v01.tsv"
  "${RESULT_DIR}/01_manifest/C452A_exact_run_file_manifest_v01.tsv"
  "${RESULT_DIR}/01_manifest/phase8e_read_link_resolution_QA_v01.tsv"
  "${RESULT_DIR}/02_mapping_inputs/C452A_exact_read_mapping_manifest_v01.tsv"
  "${RESULT_DIR}/02_mapping_inputs/phase8e_mapping_input_QA_v01.tsv"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required output missing: ${item}" >&2
    exit 2
  }
done

ITEMS=(
  "${RESULT_DIR}/00_ena_cache"
  "${RESULT_DIR}/01_manifest"
  "${RESULT_DIR}/02_mapping_inputs"
)

if [[ -d "${RESULT_DIR}/03_mapping_results" ]]; then
  ITEMS+=("${RESULT_DIR}/03_mapping_results")
fi

mkdir -p "00_docs"

tar -czf "${OUT}" "${ITEMS[@]}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 8E result package:"
echo "${OUT}"
