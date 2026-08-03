#!/usr/bin/env python3
"""Prepare leakage-checked NanoMelt FASTA and label mappings."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sequence(value: str, source: str) -> str:
    sequence = "".join(value.split()).upper()
    invalid = sorted(set(sequence) - AA)
    if not sequence or invalid:
        raise ValueError(f"{source}: invalid sequence residues={invalid}")
    return sequence


def load_rows(path: Path, split: str) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row_number, row in enumerate(reader, start=2):
            sequence = canonical_sequence(row.get("Sequence", ""), f"{path}:{row_number}")
            if split == "development":
                tm_key = "Measured apparent melting temperature (C)"
                method = row.get("Experimental method", "")
            else:
                tm_key = "Measured Tm (C) "
                method = row.get("Technique", "")
            try:
                tm_c = float(row.get(tm_key, ""))
            except ValueError as error:
                raise ValueError(f"{path}:{row_number}: invalid {tm_key}") from error
            original_id = (row.get("Id") or f"row{row_number}").strip()
            rows.append(
                {
                    "split": split,
                    "original_id": original_id,
                    "source": (row.get("Source") or "").strip(),
                    "experimental_method": (method or "").strip(),
                    "tm_c": tm_c,
                    "sequence": sequence,
                    "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                    "row_number": row_number,
                }
            )
    return rows


def deduplicate(rows: list[dict[str, object]]) -> tuple[list[dict[str, object]], int]:
    kept: list[dict[str, object]] = []
    seen: set[str] = set()
    duplicates = 0
    for row in rows:
        sequence_sha256 = str(row["sequence_sha256"])
        if sequence_sha256 in seen:
            duplicates += 1
            continue
        seen.add(sequence_sha256)
        kept.append(row)
    return kept, duplicates


def write_split(rows: list[dict[str, object]], prefix: str, output_root: Path) -> dict[str, object]:
    fasta_path = output_root / f"{prefix}.fasta"
    mapping_path = output_root / f"{prefix}.mapping.csv"
    with fasta_path.open("w", encoding="ascii", newline="\n") as fasta, mapping_path.open(
        "w", encoding="utf-8", newline=""
    ) as mapping:
        fields = [
            "record_id",
            "split",
            "original_id",
            "source",
            "experimental_method",
            "tm_c",
            "sequence_sha256",
            "sequence_length",
            "source_row_number",
        ]
        writer = csv.DictWriter(mapping, fieldnames=fields)
        writer.writeheader()
        for index, row in enumerate(rows, start=1):
            record_id = f"nanomelt_{prefix}_{index:04d}"
            sequence = str(row["sequence"])
            fasta.write(f">{record_id}\n{sequence}\n")
            writer.writerow(
                {
                    "record_id": record_id,
                    "split": row["split"],
                    "original_id": row["original_id"],
                    "source": row["source"],
                    "experimental_method": row["experimental_method"],
                    "tm_c": f"{float(row['tm_c']):.8g}",
                    "sequence_sha256": row["sequence_sha256"],
                    "sequence_length": len(sequence),
                    "source_row_number": row["row_number"],
                }
            )
    return {
        "fasta": str(fasta_path),
        "fasta_sha256": sha256_file(fasta_path),
        "mapping": str(mapping_path),
        "mapping_sha256": sha256_file(mapping_path),
        "records": len(rows),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", type=Path, required=True)
    parser.add_argument("--external", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    development = load_rows(args.development.resolve(), "development")
    external = load_rows(args.external.resolve(), "external_test")
    development, development_duplicates = deduplicate(development)
    external, external_duplicates = deduplicate(external)
    overlap = {str(row["sequence_sha256"]) for row in development} & {
        str(row["sequence_sha256"]) for row in external
    }
    # Preserve the immutable source CSV, but exclude exact development matches
    # from the derived external set. Reporting them as independent evidence
    # would otherwise inflate performance.
    external = [row for row in external if str(row["sequence_sha256"]) not in overlap]

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": 1,
        "purpose": "NanoMelt frozen-embedding thermostability head",
        "policy": {
            "development": "fit, nested cross-validation, and model selection",
            "external_test": "reserved; never fit, tune, threshold, or calibrate",
            "exact_cross_split_overlap_removed_from_external": len(overlap),
        },
        "sources": {
            "development": {
                "path": str(args.development.resolve()),
                "sha256": sha256_file(args.development.resolve()),
                "raw_rows": len(development) + development_duplicates,
                "exact_duplicates_removed": development_duplicates,
            },
            "external_test": {
                "path": str(args.external.resolve()),
                "sha256": sha256_file(args.external.resolve()),
                "raw_rows": len(external) + external_duplicates + len(overlap),
                "exact_duplicates_removed": external_duplicates,
                "exact_development_overlaps_removed": len(overlap),
            },
        },
        "outputs": {
            "development": write_split(development, "development", output_root),
            "external_test": write_split(external, "external_test", output_root),
        },
    }
    manifest_path = output_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
