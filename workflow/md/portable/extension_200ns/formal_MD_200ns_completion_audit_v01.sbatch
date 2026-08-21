#!/bin/bash
#SBATCH --job-name=mbmcr_200qa
#SBATCH --partition=AMD_9654
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/00_completion_audit.%j.out
#SBATCH --error=logs/00_completion_audit.%j.err

set -euo pipefail

ROOT=${MBMCR_PROJECT_ROOT:?Set MBMCR_PROJECT_ROOT to the formal MD project root}
EXT=${ROOT}/06_MD_refinement/200ns_extension_v01
PIPE=${EXT}/analysis_pipeline_v01
CORRECTION=${ROOT}/06_MD_refinement/REP04_table11_correction_v01
BUNDLE=${CORRECTION}/postprocessing_bundle_v01
ENV_BIN=${MBMCR_ENV_BIN:?Set MBMCR_ENV_BIN to the audited MD environment bin directory}
MANIFEST=${BUNDLE}/source_data/MD_formal_manifest_REP04_corrected_hybrid_v02.tsv
PRODUCTION=${CORRECTION}/results/formal_production_REP04_corrected_hybrid_v02
QA=${PIPE}/QA

mkdir -p "${PIPE}/logs" "${QA}"
export PYTHONNOUSERSITE=1

exec "${ENV_BIN}/python" "${PIPE}/scripts/audit_completed_formal_md_200ns_v01.py" \
  --manifest "${MANIFEST}" \
  --production-root "${PRODUCTION}" \
  --output-json "${QA}/formal_MD_200ns_completion_audit_v01.json" \
  --output-tsv "${QA}/formal_MD_200ns_completion_audit_v01.tsv" \
  --require-all
