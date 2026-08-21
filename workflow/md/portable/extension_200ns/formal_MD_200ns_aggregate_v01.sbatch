#!/bin/bash
#SBATCH --job-name=mbmcr_200agg
#SBATCH --partition=AMD_9654
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/03_aggregate.%j.out
#SBATCH --error=logs/03_aggregate.%j.err

set -euo pipefail

ROOT=${MBMCR_PROJECT_ROOT:?Set MBMCR_PROJECT_ROOT to the formal MD project root}
EXT=${ROOT}/06_MD_refinement/200ns_extension_v01
PIPE=${EXT}/analysis_pipeline_v01
CORRECTION=${ROOT}/06_MD_refinement/REP04_table11_correction_v01
BUNDLE=${CORRECTION}/postprocessing_bundle_v01
ENV_BIN=${MBMCR_ENV_BIN:?Set MBMCR_ENV_BIN to the audited MD environment bin directory}
MANIFEST=${BUNDLE}/source_data/MD_formal_manifest_REP04_corrected_hybrid_v02.tsv
PROTOCOL=${BUNDLE}/protocols/formal_DCD_whole_unwrapped_aligned_analysis_protocol_v01.tsv
HOMOLOGY=${BUNDLE}/protocols/pocket_residue_homology_map_REP04_corrected_v03.tsv
ANALYSIS=${EXT}/formal_DCD_analysis_whole_unwrapped_aligned_200ns_v01
QA=${PIPE}/QA
AGGREGATE=${ANALYSIS}/aggregate_200ns_v01

mkdir -p "${PIPE}/logs" "${AGGREGATE}"
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

exec "${ENV_BIN}/python" "${PIPE}/scripts/aggregate_formal_DCD_analysis_200ns_v01.py" \
  --manifest "${MANIFEST}" \
  --analysis-root "${ANALYSIS}" \
  --protocol "${PROTOCOL}" \
  --per-run-script "${PIPE}/scripts/analyze_formal_DCD_whole_unwrapped_aligned_200ns_v01.py" \
  --homology-map "${HOMOLOGY}" \
  --aligned-dcd-audit "${QA}/formal_aligned_DCD_output_audit_200ns_v01.json" \
  --completion-audit "${QA}/formal_MD_200ns_completion_audit_v01.json" \
  --output-dir "${AGGREGATE}" \
  --require-all
