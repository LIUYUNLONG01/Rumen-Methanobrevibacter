#!/usr/bin/env bash
set -Eeuo pipefail

ANALYSIS_DIR="${1:-${HOME}/liuyunlong/projects/Mb_MCR_smallpaper_v01}"
ENV_PREFIX="${2:-${HOME}/anaconda3/envs/mb_mcr_annotation}"
DB_ROOT="${3:-${HOME}/liuyunlong/databases/mb_mcr_annotation_v01}"
THREADS="${4:-8}"

CURL="${ENV_PREFIX}/bin/curl"
HMM_PRESS="${ENV_PREFIX}/bin/hmmpress"
DIAMOND="${ENV_PREFIX}/bin/diamond"

KOFAM_RELEASE="2026-05-01"
KOFAM_ARCHIVE_BASE="https://www.genome.jp/ftp/db/kofam/archives/${KOFAM_RELEASE}"
KOFAM_CURRENT_BASE="https://www.genome.jp/ftp/db/kofam"
KOFAM_SOURCE_RESOLVED="${KOFAM_RELEASE}"
PFAM_BASE="https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release"
UNIPROT_BASE="https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete"

RAW="${DB_ROOT}/00_raw"
KOFAM="${DB_ROOT}/01_kofam_${KOFAM_RELEASE}"
PFAM="${DB_ROOT}/02_pfam_current"
SWISSPROT="${DB_ROOT}/03_uniprot_swissprot_current"
MANIFEST="${DB_ROOT}/04_manifest"

for path in \
  "${CURL}" \
  "${HMM_PRESS}" \
  "${DIAMOND}"; do
  [[ -x "${path}" ]] || {
    echo "[ERROR] Required executable missing: ${path}" >&2
    exit 2
  }
done

mkdir -p \
  "${RAW}/kofam" \
  "${RAW}/pfam" \
  "${RAW}/swissprot" \
  "${KOFAM}" \
  "${PFAM}" \
  "${SWISSPROT}" \
  "${MANIFEST}"

download_file() {
  local url="$1"
  local destination="$2"

  if [[ -s "${destination}" ]]; then
    echo "[INFO] Reusing existing download: ${destination}"
    return 0
  fi

  echo "[INFO] Downloading: ${url}"

  "${CURL}" \
    --location \
    --fail \
    --retry 30 \
    --retry-delay 10 \
    --retry-all-errors \
    --connect-timeout 60 \
    --continue-at - \
    --show-error \
    --output "${destination}" \
    "${url}"

}

download_with_fallback() {
  local primary_url="$1"
  local fallback_url="$2"
  local destination="$3"

  if [[ -s "${destination}" ]]; then
    echo "[INFO] Reusing existing download: ${destination}"
    return 0
  fi

  echo "[INFO] Downloading fixed archive: ${primary_url}"

  if ! "${CURL}" \
    --location \
    --fail \
    --retry 8 \
    --retry-delay 10 \
    --retry-all-errors \
    --connect-timeout 60 \
    --continue-at - \
    --show-error \
    --output "${destination}" \
    "${primary_url}"; then

    echo "[WARN] Fixed KOfam archive download failed."
    echo "[WARN] Falling back to the current KOfam release."
    rm -f "${destination}"
    KOFAM_SOURCE_RESOLVED="current_fallback"

    "${CURL}" \
      --location \
      --fail \
      --retry 30 \
      --retry-delay 10 \
      --retry-all-errors \
      --connect-timeout 60 \
      --continue-at - \
      --show-error \
      --output "${destination}" \
      "${fallback_url}"
  fi
}

echo "[STEP 1/6] Downloading fixed KOfam release ${KOFAM_RELEASE}."

download_with_fallback \
  "${KOFAM_ARCHIVE_BASE}/ko_list.gz" \
  "${KOFAM_CURRENT_BASE}/ko_list.gz" \
  "${RAW}/kofam/ko_list.gz"

download_with_fallback \
  "${KOFAM_ARCHIVE_BASE}/profiles.tar.gz" \
  "${KOFAM_CURRENT_BASE}/profiles.tar.gz" \
  "${RAW}/kofam/profiles.tar.gz"

gzip -t "${RAW}/kofam/ko_list.gz"
gzip -t "${RAW}/kofam/profiles.tar.gz"

if [[ ! -s "${KOFAM}/ko_list" ]]; then
  gzip -cd \
    "${RAW}/kofam/ko_list.gz" \
    > "${KOFAM}/ko_list"
fi

if [[ ! -f "${KOFAM}/profiles/prokaryote.hal" ]]; then
  rm -rf "${KOFAM}/profiles"
  tar -xzf \
    "${RAW}/kofam/profiles.tar.gz" \
    -C "${KOFAM}"
fi

[[ -s "${KOFAM}/ko_list" ]] || {
  echo "[ERROR] KOfam ko_list was not prepared." >&2
  exit 3
}

[[ -f "${KOFAM}/profiles/prokaryote.hal" ]] || {
  echo "[ERROR] KOfam prokaryote.hal was not found after extraction." >&2
  exit 3
}

echo "[STEP 2/6] Downloading Pfam current release."

download_file \
  "${PFAM_BASE}/Pfam-A.hmm.gz" \
  "${RAW}/pfam/Pfam-A.hmm.gz"

download_file \
  "${PFAM_BASE}/Pfam.version.gz" \
  "${RAW}/pfam/Pfam.version.gz"

download_file \
  "${PFAM_BASE}/md5_checksums" \
  "${RAW}/pfam/md5_checksums"

gzip -t "${RAW}/pfam/Pfam-A.hmm.gz"
gzip -t "${RAW}/pfam/Pfam.version.gz"

PFAM_EXPECTED_MD5="$(
  awk '$2 == "Pfam-A.hmm.gz" {print $1}' \
    "${RAW}/pfam/md5_checksums" \
    | head -n 1
)"

if [[ -n "${PFAM_EXPECTED_MD5}" ]]; then
  PFAM_OBSERVED_MD5="$(
    md5sum \
      "${RAW}/pfam/Pfam-A.hmm.gz" \
      | awk '{print $1}'
  )"

  [[ "${PFAM_EXPECTED_MD5}" == "${PFAM_OBSERVED_MD5}" ]] || {
    echo "[ERROR] Pfam-A.hmm.gz MD5 mismatch." >&2
    echo "[ERROR] expected=${PFAM_EXPECTED_MD5}" >&2
    echo "[ERROR] observed=${PFAM_OBSERVED_MD5}" >&2
    exit 3
  }
fi

if [[ ! -s "${PFAM}/Pfam-A.hmm" ]]; then
  gzip -cd \
    "${RAW}/pfam/Pfam-A.hmm.gz" \
    > "${PFAM}/Pfam-A.hmm"
fi

if [[ ! -s "${PFAM}/Pfam-A.hmm.h3p" ]]; then
  "${HMM_PRESS}" \
    -f \
    "${PFAM}/Pfam-A.hmm"
fi

gzip -cd \
  "${RAW}/pfam/Pfam.version.gz" \
  > "${PFAM}/Pfam.version.txt"

echo "[STEP 3/6] Downloading UniProtKB/Swiss-Prot."

download_file \
  "${UNIPROT_BASE}/uniprot_sprot.fasta.gz" \
  "${RAW}/swissprot/uniprot_sprot.fasta.gz"

download_file \
  "${UNIPROT_BASE}/reldate.txt" \
  "${RAW}/swissprot/reldate.txt"

gzip -t \
  "${RAW}/swissprot/uniprot_sprot.fasta.gz"

if [[ ! -s "${SWISSPROT}/uniprot_sprot.fasta" ]]; then
  gzip -cd \
    "${RAW}/swissprot/uniprot_sprot.fasta.gz" \
    > "${SWISSPROT}/uniprot_sprot.fasta"
fi

echo "[STEP 4/6] Building DIAMOND Swiss-Prot database."

if [[ ! -s "${SWISSPROT}/uniprot_sprot.dmnd" ]]; then
  "${DIAMOND}" makedb \
    --in "${SWISSPROT}/uniprot_sprot.fasta" \
    --db "${SWISSPROT}/uniprot_sprot" \
    --threads "${THREADS}"
fi

echo "[STEP 5/6] Recording database versions and checksums."

{
  echo -e "database\tversion_or_release\tpath"
  echo -e "KOfam\t${KOFAM_SOURCE_RESOLVED}\t${KOFAM}"
  echo -e "Pfam\t$(tr '\n' ' ' < "${PFAM}/Pfam.version.txt")\t${PFAM}"
  echo -e "UniProtKB_Swiss-Prot\t$(head -n 3 "${RAW}/swissprot/reldate.txt" | tr '\n' ' ')\t${SWISSPROT}"
} > "${MANIFEST}/database_versions_v01.tsv"

sha256sum \
  "${RAW}/kofam/ko_list.gz" \
  "${RAW}/kofam/profiles.tar.gz" \
  "${RAW}/pfam/Pfam-A.hmm.gz" \
  "${RAW}/pfam/Pfam.version.gz" \
  "${RAW}/swissprot/uniprot_sprot.fasta.gz" \
  > "${MANIFEST}/downloaded_database_SHA256_v01.txt"

du -sh \
  "${KOFAM}" \
  "${PFAM}" \
  "${SWISSPROT}" \
  > "${MANIFEST}/database_disk_usage_v01.txt"

printf '%s
' "${KOFAM_SOURCE_RESOLVED}" \
  > "${MANIFEST}/KOfam_source_resolved_v01.txt"

date -u +"%Y-%m-%dT%H:%M:%SZ" \
  > "${MANIFEST}/database_setup_completed_UTC_v01.txt"

echo "[STEP 6/6] Final database checks."

[[ -s "${KOFAM}/profiles/prokaryote.hal" ]]
[[ -s "${KOFAM}/ko_list" ]]
[[ -s "${PFAM}/Pfam-A.hmm.h3p" ]]
[[ -s "${SWISSPROT}/uniprot_sprot.dmnd" ]]

touch "${DB_ROOT}/DATABASES_READY_v01"

echo "[DONE] Candidate-annotation databases are ready:"
echo "${DB_ROOT}"
