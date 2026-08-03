#!/usr/bin/env python3
"""Verify byte sizes and SHA256 values in an ESM-C result manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("result_directory", type=Path)
    args = parser.parse_args()
    result_directory = args.result_directory.resolve()
    manifest_path = result_directory / "manifest.json"
    with manifest_path.open("r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    failures: list[str] = []
    possible_sequence_leaks: list[str] = []
    for record in manifest.get("files", []):
        path = result_directory / str(record["name"])
        if not path.is_file():
            failures.append(f"missing:{path.name}")
            continue
        if path.stat().st_size != int(record["bytes"]):
            failures.append(f"size_mismatch:{path.name}")
            continue
        if sha256(path) != str(record["sha256"]):
            failures.append(f"sha256_mismatch:{path.name}")
            continue
        if path.suffix.lower() in {".csv", ".json", ".txt"}:
            text = path.read_text(encoding="utf-8", errors="replace")
            if re.search(r"[ACDEFGHIKLMNPQRSTVWY]{80,}", text):
                possible_sequence_leaks.append(path.name)
    if possible_sequence_leaks:
        failures.append(
            "possible_amino_acid_sequence_leak:"
            + ",".join(possible_sequence_leaks)
        )
    if failures:
        raise SystemExit("Manifest verification failed: " + ", ".join(failures))
    print(
        json.dumps(
            {
                "verified": True,
                "manifest": str(manifest_path),
                "file_count": len(manifest.get("files", [])),
                "possible_amino_acid_sequence_leaks": 0,
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
