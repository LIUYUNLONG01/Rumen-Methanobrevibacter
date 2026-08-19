#!/usr/bin/env bash
set -Eeuo pipefail

ENV_PREFIX="${1:-${HOME}/anaconda3/envs/mb_mcr_annotation}"

TOOLS=(
  python
  exec_annotation
  hmmsearch
  hmmscan
  hmmpress
  diamond
  seqkit
  curl
  wget
  pigz
  parallel
)

FAILED=0

for tool in "${TOOLS[@]}"; do
  path="${ENV_PREFIX}/bin/${tool}"

  if [[ -x "${path}" ]]; then
    echo -e "${tool}\tPASS\t${path}"
  else
    echo -e "${tool}\tFAIL\t${path}"
    FAILED=1
  fi
done

"${ENV_PREFIX}/bin/python" - <<'PY'
import importlib

packages = [
    "pandas",
    "Bio",
    "numpy",
    "scipy",
    "yaml",
]

failed = []

for package in packages:
    try:
        module = importlib.import_module(package)
        version = getattr(module, "__version__", "")
        print(f"{package}\tPASS\t{version}")
    except Exception as error:
        print(f"{package}\tFAIL\t{error}")
        failed.append(package)

if failed:
    raise SystemExit(1)
PY

if [[ "${FAILED}" -ne 0 ]]; then
  echo "[ERROR] Candidate-annotation environment check failed." >&2
  exit 1
fi

echo "[DONE] All candidate-annotation environment checks passed."
