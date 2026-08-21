#!/bin/bash
#SBATCH --job-name=mbmcr_200dcd
#SBATCH --partition=AMD_9A14
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=0-35%18
#SBATCH --output=logs/01_DCD_analysis.%A_%a.out
#SBATCH --error=logs/01_DCD_analysis.%A_%a.err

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
PRODUCTION=${CORRECTION}/results/formal_production_REP04_corrected_hybrid_v02
ANALYSIS=${EXT}/formal_DCD_analysis_whole_unwrapped_aligned_200ns_v01

mkdir -p "${PIPE}/logs" "${ANALYSIS}/per_run"
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}

exec "${ENV_BIN}/python" "${PIPE}/scripts/analyze_formal_DCD_whole_unwrapped_aligned_200ns_v01.py" \
  --run-index "${SLURM_ARRAY_TASK_ID}" \
  --manifest "${MANIFEST}" \
  --production-root "${PRODUCTION}" \
  --output-root "${ANALYSIS}" \
  --homology-map "${HOMOLOGY}" \
  --protocol "${PROTOCOL}" \
  --max-chunks 200 \
  --write-aligned-dcd
