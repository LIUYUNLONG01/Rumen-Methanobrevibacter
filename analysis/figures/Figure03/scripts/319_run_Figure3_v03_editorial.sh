#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUNDLE_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
NCC_DIR="$(cd "${BUNDLE_DIR}/../../../.." && pwd)"
DEFAULT_ENV_PYTHON="${NCC_DIR}/.conda_envs/docking-md/bin/python"

if [[ -z "${PYTHON_BIN:-}" && -x "${DEFAULT_ENV_PYTHON}" ]]; then
  PYTHON_BIN="${DEFAULT_ENV_PYTHON}"
else
  PYTHON_BIN="${PYTHON_BIN:-python3}"
fi

export MPLCONFIGDIR="${MPLCONFIGDIR:-${BUNDLE_DIR}/.mplconfig}"
mkdir -p "${MPLCONFIGDIR}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/318_render_Figure3_HypA_recruitment_v03_editorial.py" \
  --project-dir "${BUNDLE_DIR}"

ARCHIVE="${BUNDLE_DIR}/outputs/Figure3_v03_editorial_submission_bundle.zip"
(
  cd "${BUNDLE_DIR}"
  zip -q -FS -r "${ARCHIVE}" \
    outputs/Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial.pdf \
    outputs/Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial.png \
    outputs/Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial.svg \
    outputs/Figure3_HypA_recruitment_and_MCRII_locus_remodelling_v03_editorial_preview.png \
    outputs/panels_v03_editorial \
    source_data \
    scripts/318_render_Figure3_HypA_recruitment_v03_editorial.py \
    scripts/319_run_Figure3_v03_editorial.sh \
    docs/Figure3_v03_editorial_release_notes.md \
    QA/Figure3_v03_editorial_data_and_render_QA.tsv \
    provenance/Figure3_v03_editorial_artifact_manifest.tsv
)

ARCHIVE_BYTES="$(wc -c < "${ARCHIVE}" | tr -d ' ')"
ARCHIVE_SHA256="$(shasum -a 256 "${ARCHIVE}" | awk '{print $1}')"
printf 'artifact\tbytes\tsha256\n%s\t%s\t%s\n' \
  "outputs/$(basename "${ARCHIVE}")" "${ARCHIVE_BYTES}" "${ARCHIVE_SHA256}" \
  > "${BUNDLE_DIR}/provenance/Figure3_v03_editorial_submission_bundle_SHA256.tsv"

printf 'Figure 3 v03 editorial outputs written to:\n%s\n' "${BUNDLE_DIR}/outputs"
