#!/usr/bin/env bash
set -Eeuo pipefail

ENV_PREFIX="${1:-${HOME}/anaconda3/envs/mb_mcr_quality}"
DB_ROOT="${2:-${HOME}/liuyunlong/databases/checkm2_v1.1.0}"

CHECKM2="${ENV_PREFIX}/bin/checkm2"

[[ -x "${CHECKM2}" ]] || {
  echo "[ERROR] CheckM2 executable missing: ${CHECKM2}" >&2
  exit 2
}

mkdir -p "${DB_ROOT}"

find_database() {
  find "${DB_ROOT}" -type f -name 'uniref100.KO.1.dmnd' \
    -size +0c -print -quit 2>/dev/null || true
}

DB_FILE="$(find_database)"

if [[ -z "${DB_FILE}" ]]; then
  echo "[INFO] Downloading the CheckM2 database to: ${DB_ROOT}"
  "${CHECKM2}" database \
    --download \
    --path "${DB_ROOT}"

  DB_FILE="$(find_database)"
fi

[[ -n "${DB_FILE}" && -s "${DB_FILE}" ]] || {
  echo "[ERROR] CheckM2 database file was not found under: ${DB_ROOT}" >&2
  exit 3
}

{
  echo -e "field\tvalue"
  echo -e "checkm2_executable\t${CHECKM2}"
  echo -e "checkm2_version\t$("${CHECKM2}" --version 2>&1 | head -n 1)"
  echo -e "database_file\t${DB_FILE}"
  echo -e "database_size_bytes\t$(stat -c '%s' "${DB_FILE}")"
  echo -e "database_sha256\t$(sha256sum "${DB_FILE}" | awk '{print $1}')"
  echo -e "prepared_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "${DB_ROOT}/CHECKM2_DATABASE_METADATA.tsv"

echo "[DONE] CheckM2 database ready:"
echo "${DB_FILE}"
