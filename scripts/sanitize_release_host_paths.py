#!/usr/bin/env python3
"""Redact host-specific absolute paths in public JSON and text metadata."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any


HOST_PATH = re.compile(
    r"/(?:Users|home|public|scratch|mnt/data|Volumes)/[^\s\"'`]+"
)


def replacement(match: re.Match[str]) -> str:
    value = match.group(0).rstrip(".,;:)]}")
    suffix = match.group(0)[len(value) :]
    return f"<HOST_PATH_REDACTED>/{Path(value).name}{suffix}"


def redact_string(value: str) -> str:
    return HOST_PATH.sub(replacement, value)


def redact_json(value: Any) -> Any:
    if isinstance(value, dict):
        return {
            redact_string(key) if isinstance(key, str) else key: redact_json(item)
            for key, item in value.items()
        }
    if isinstance(value, list):
        return [redact_json(item) for item in value]
    if isinstance(value, str):
        return redact_string(value)
    return value


def sanitize(path: Path) -> int:
    original = path.read_text(encoding="utf-8")
    if path.suffix.lower() == ".json":
        payload = redact_json(json.loads(original))
        updated = json.dumps(payload, indent=2, ensure_ascii=False) + "\n"
    else:
        updated = redact_string(original)
    if updated == original:
        return 0
    path.write_text(updated, encoding="utf-8")
    return 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=Path)
    args = parser.parse_args()
    changed = 0
    for path in args.paths:
        changed += sanitize(path)
    print(f"sanitized_files={changed}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
