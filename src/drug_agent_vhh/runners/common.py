from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


def load_request() -> tuple[dict[str, Any], Path]:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request", required=True)
    parser.add_argument("--response", required=True)
    args = parser.parse_args()
    with Path(args.request).open("r", encoding="utf-8") as handle:
        request = json.load(handle)
    return request, Path(args.response)


def write_response(path: Path, value: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


def first_fasta_sequence(path: str | Path) -> str:
    parts: list[str] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if parts:
                    break
                continue
            parts.append(line)
    sequence = "".join(parts).upper()
    if not sequence:
        raise ValueError(f"No sequence found in {path}")
    return sequence
