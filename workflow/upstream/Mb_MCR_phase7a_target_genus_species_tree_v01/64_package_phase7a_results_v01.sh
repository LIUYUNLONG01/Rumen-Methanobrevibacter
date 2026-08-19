#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase7a_target_genus_species_tree_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

REQUIRED=(
  "09_target_genus/01_curated_tables"
  "09_target_genus/03_species_tree/01_inputs"
  "09_target_genus/03_species_tree/02_iqtree"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required result missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"

tar -czf "${OUT}" "${REQUIRED[@]}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 7A result package:"
echo "${OUT}"
