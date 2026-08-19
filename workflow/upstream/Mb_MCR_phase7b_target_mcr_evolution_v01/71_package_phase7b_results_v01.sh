#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="${ANALYSIS_DIR}/00_docs/Mb_MCR_phase7b_target_mcr_evolution_${STAMP}.tar.gz"

cd "${ANALYSIS_DIR}"

REQUIRED=(
  "10_target_mcr_evolution/01_inputs"
  "10_target_mcr_evolution/02_gene_trees"
  "10_target_mcr_evolution/03_audit"
  "10_target_mcr_evolution/04_itol"
)

for item in "${REQUIRED[@]}"; do
  [[ -e "${item}" ]] || {
    echo "[ERROR] Required Phase 7B output missing: ${item}" >&2
    exit 2
  }
done

mkdir -p "00_docs"
tar -czf "${OUT}" "${REQUIRED[@]}"

[[ -s "${OUT}" ]] || {
  echo "[ERROR] Package was not created: ${OUT}" >&2
  exit 3
}

echo "[DONE] Phase 7B result package:"
echo "${OUT}"
