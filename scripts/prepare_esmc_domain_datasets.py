#!/usr/bin/env python3
"""Prepare source-separated VHH versus human-VH distribution datasets."""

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


def read_fasta(path: Path, source: str, label: int) -> tuple[list[dict[str, object]], int]:
    rows: list[dict[str, object]] = []
    invalid_records = 0
    original_id: str | None = None
    chunks: list[str] = []

    def commit() -> None:
        nonlocal invalid_records
        if original_id is None:
            return
        sequence = "".join(chunks).replace(" ", "").upper()
        invalid = sorted(set(sequence) - AA)
        if not sequence or invalid:
            invalid_records += 1
            return
        rows.append(
            {
                "original_id": original_id,
                "source": source,
                "label": label,
                "sequence": sequence,
                "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            }
        )

    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            commit()
            original_id = line[1:].split()[0]
            chunks = []
        elif original_id is None:
            raise ValueError(f"{path}: sequence before first FASTA header")
        else:
            chunks.append(line)
    commit()
    return rows, invalid_records


def resolve_rows(rows: list[dict[str, object]], excluded: set[str] | None = None):
    excluded = excluded or set()
    labels_by_hash: dict[str, set[int]] = {}
    for row in rows:
        labels_by_hash.setdefault(str(row["sequence_sha256"]), set()).add(int(row["label"]))
    conflicts = {key for key, labels in labels_by_hash.items() if len(labels) > 1}
    kept: list[dict[str, object]] = []
    seen: set[str] = set()
    duplicate_count = 0
    overlap_count = 0
    for row in rows:
        key = str(row["sequence_sha256"])
        if key in conflicts:
            continue
        if key in excluded:
            overlap_count += 1
            continue
        if key in seen:
            duplicate_count += 1
            continue
        seen.add(key)
        kept.append(row)
    return kept, {
        "conflicting_sequence_hashes_removed": len(conflicts),
        "same_label_exact_duplicates_removed": duplicate_count,
        "development_overlaps_removed": overlap_count,
    }


def write_split(rows: list[dict[str, object]], split: str, root: Path) -> dict[str, object]:
    fasta_path = root / f"{split}.fasta"
    mapping_path = root / f"{split}.mapping.csv"
    with fasta_path.open("w", encoding="ascii", newline="\n") as fasta, mapping_path.open(
        "w", encoding="utf-8", newline=""
    ) as mapping:
        fields = [
            "record_id",
            "split",
            "label",
            "label_semantics",
            "source",
            "original_id",
            "sequence_sha256",
            "sequence_length",
        ]
        writer = csv.DictWriter(mapping, fieldnames=fields)
        writer.writeheader()
        for index, row in enumerate(rows, start=1):
            record_id = f"domain_{split}_{index:05d}"
            sequence = str(row["sequence"])
            fasta.write(f">{record_id}\n{sequence}\n")
            writer.writerow(
                {
                    "record_id": record_id,
                    "split": split,
                    "label": row["label"],
                    "label_semantics": "camelid_VHH_source" if row["label"] else "human_VH_source",
                    "source": row["source"],
                    "original_id": row["original_id"],
                    "sequence_sha256": row["sequence_sha256"],
                    "sequence_length": len(sequence),
                }
            )
    return {
        "records": len(rows),
        "class_counts": {
            "camelid_VHH_source": sum(int(row["label"]) == 1 for row in rows),
            "human_VH_source": sum(int(row["label"]) == 0 for row in rows),
        },
        "fasta": str(fasta_path),
        "fasta_sha256": sha256_file(fasta_path),
        "mapping": str(mapping_path),
        "mapping_sha256": sha256_file(mapping_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sequence-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()
    source_root = args.sequence_root.resolve()
    specifications = {
        "development": [
            ("vhh_oas.fasta", "TNP_vhh_oas", 1),
            ("vh_oas.fasta", "TNP_human_vh_oas", 0),
        ],
        "source_ood_test": [
            ("vhh_tsd.fasta", "TNP_vhh_therapeutic_stage", 1),
            ("vhh_pdn_lit.fasta", "TNP_vhh_literature", 1),
            ("vhh_pdn_pat.fasta", "TNP_vhh_patent", 1),
            ("vhh_pdn_struc.fasta", "TNP_vhh_structure", 1),
            ("vh_tsd.fasta", "TNP_human_vh_therapeutic_stage", 0),
        ],
    }
    raw: dict[str, list[dict[str, object]]] = {}
    source_files: dict[str, dict[str, object]] = {}
    for split, specs in specifications.items():
        raw[split] = []
        for filename, source, label in specs:
            path = source_root / filename
            rows, invalid_records = read_fasta(path, source, label)
            raw[split].extend(rows)
            source_files[filename] = {
                "path": str(path),
                "sha256": sha256_file(path),
                "records": len(rows),
                "nonstandard_or_empty_records_excluded": invalid_records,
                "source_label": source,
                "class": label,
            }

    development, development_filter = resolve_rows(raw["development"])
    development_hashes = {str(row["sequence_sha256"]) for row in development}
    source_ood, source_ood_filter = resolve_rows(raw["source_ood_test"], development_hashes)
    if not development or not source_ood:
        raise RuntimeError("A prepared split is empty")

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": 1,
        "purpose": "Frozen ESM-C source-domain classification head",
        "label_warning": (
            "Labels identify source corpora (camelid VHH versus human VH). They are not "
            "experimental human immunogenicity, full nativeness, or therapeutic success labels."
        ),
        "split_policy": {
            "development": "OAS source only; fit/tune/cross-validate",
            "source_ood_test": "therapeutic-stage/literature/patent/structure sources only; no fit/tune",
            "exact_development_overlap": "removed from source_ood_test",
        },
        "source_files": source_files,
        "filters": {
            "development": development_filter,
            "source_ood_test": source_ood_filter,
        },
        "outputs": {
            "development": write_split(development, "development", output_root),
            "source_ood_test": write_split(source_ood, "source_ood_test", output_root),
        },
    }
    manifest_path = output_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
