#!/usr/bin/env python3
"""Prepare leakage-checked RP3Net official and prospective expression data."""

from __future__ import annotations

import argparse
import csv
import gzip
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


def read_gzip_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    record_id: str | None = None
    chunks: list[str] = []

    def commit() -> None:
        if record_id is None:
            return
        sequence = "".join(chunks).upper()
        invalid = sorted(set(sequence) - AA)
        if not sequence or invalid:
            raise ValueError(f"{path}:{record_id}: invalid residues={invalid}")
        if record_id in records:
            raise ValueError(f"{path}: duplicate FASTA id={record_id}")
        records[record_id] = sequence

    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                commit()
                record_id = line[1:].split()[0]
                chunks = []
            elif record_id is None:
                raise ValueError(f"{path}: sequence before header")
            else:
                chunks.append(line)
    commit()
    return records


def resolve_split(rows: list[dict[str, object]], excluded: set[str]):
    labels: dict[str, set[int]] = {}
    for row in rows:
        labels.setdefault(str(row["sequence_sha256"]), set()).add(int(row["label"]))
    conflicts = {key for key, values in labels.items() if len(values) > 1}
    kept: list[dict[str, object]] = []
    seen: set[str] = set()
    duplicates = overlaps = conflict_rows = 0
    for row in rows:
        key = str(row["sequence_sha256"])
        if key in conflicts:
            conflict_rows += 1
        elif key in excluded:
            overlaps += 1
        elif key in seen:
            duplicates += 1
        else:
            seen.add(key)
            kept.append(row)
    return kept, {
        "conflicting_hashes": len(conflicts),
        "conflicting_rows_removed": conflict_rows,
        "same_label_exact_duplicates_removed": duplicates,
        "earlier_split_exact_overlaps_removed": overlaps,
    }


def write_rows(rows: list[dict[str, object]], prefix: str, output_root: Path):
    fasta_path = output_root / f"{prefix}.fasta"
    mapping_path = output_root / f"{prefix}.mapping.csv"
    fields = [
        "record_id",
        "split",
        "label",
        "source",
        "original_id",
        "fasta_id",
        "sequence_sha256",
        "sequence_length",
        "rp3_score",
        "experiment_2",
    ]
    with fasta_path.open("w", encoding="ascii", newline="\n") as fasta, mapping_path.open(
        "w", encoding="utf-8", newline=""
    ) as mapping:
        writer = csv.DictWriter(mapping, fieldnames=fields)
        writer.writeheader()
        for index, row in enumerate(rows, start=1):
            record_id = f"rp3_{prefix}_{index:06d}"
            sequence = str(row["sequence"])
            fasta.write(f">{record_id}\n{sequence}\n")
            writer.writerow(
                {
                    "record_id": record_id,
                    "split": row["split"],
                    "label": row["label"],
                    "source": row.get("source", ""),
                    "original_id": row.get("original_id", ""),
                    "fasta_id": row.get("fasta_id", ""),
                    "sequence_sha256": row["sequence_sha256"],
                    "sequence_length": len(sequence),
                    "rp3_score": row.get("rp3_score", ""),
                    "experiment_2": row.get("experiment_2", ""),
                }
            )
    return {
        "records": len(rows),
        "class_counts": {"expressed": sum(int(row["label"]) == 1 for row in rows), "failed": sum(int(row["label"]) == 0 for row in rows)},
        "fasta": str(fasta_path),
        "fasta_sha256": sha256_file(fasta_path),
        "mapping": str(mapping_path),
        "mapping_sha256": sha256_file(mapping_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--official-labels", type=Path, required=True)
    parser.add_argument("--official-fasta", type=Path, required=True)
    parser.add_argument("--prospective-labels", type=Path, required=True)
    parser.add_argument("--prospective-fasta", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    official_sequences = read_gzip_fasta(args.official_fasta.resolve())
    split_rows: dict[str, list[dict[str, object]]] = {name: [] for name in ("TRAIN", "VALIDATION", "TEST")}
    missing_fasta = 0
    with gzip.open(args.official_labels.resolve(), "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            sequence = official_sequences.get(row["fasta_id"])
            if sequence is None:
                missing_fasta += 1
                continue
            split = row["ds_type"].upper()
            if split not in split_rows:
                raise ValueError(f"Unexpected ds_type={split}")
            split_rows[split].append(
                {
                    "split": split,
                    "label": 1 if row["yield_binary"].lower() == "true" else 0,
                    "source": row["source"],
                    "original_id": row["id"],
                    "fasta_id": row["fasta_id"],
                    "sequence": sequence,
                    "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                }
            )
    if missing_fasta:
        raise RuntimeError(f"Official labels missing FASTA sequences: {missing_fasta}")

    excluded: set[str] = set()
    official_kept: list[dict[str, object]] = []
    filters: dict[str, object] = {}
    counts: dict[str, object] = {}
    for split in ("TRAIN", "VALIDATION", "TEST"):
        kept, filter_stats = resolve_split(split_rows[split], excluded)
        filters[split] = filter_stats
        counts[split] = {"raw": len(split_rows[split]), "kept": len(kept)}
        excluded.update(str(row["sequence_sha256"]) for row in kept)
        official_kept.extend(kept)

    prospective_sequences = read_gzip_fasta(args.prospective_fasta.resolve())
    prospective_rows: list[dict[str, object]] = []
    with args.prospective_labels.resolve().open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            sequence = prospective_sequences.get(row["id"])
            if sequence is None:
                raise RuntimeError(f"Prospective label missing FASTA sequence: {row['id']}")
            prospective_rows.append(
                {
                    "split": "PROSPECTIVE",
                    "label": 1 if row["experiment_2"].strip() == "Passed" else 0,
                    "source": "AZ_prospective_E_coli_screen",
                    "original_id": row["id"],
                    "fasta_id": row["id"],
                    "sequence": sequence,
                    "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
                    "rp3_score": row["rp3_score"],
                    "experiment_2": row["experiment_2"],
                }
            )
    prospective_kept, prospective_filter = resolve_split(prospective_rows, excluded)
    if len(prospective_kept) != 97:
        raise RuntimeError(f"Expected 97 prospective records after checks; got {len(prospective_kept)}")

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    manifest = {
        "schema_version": 1,
        "purpose": "Frozen ESM-C E. coli recombinant protein expression transfer head",
        "target_domain_warning": "General tagged protein constructs; not monomeric VHH expression-yield labels.",
        "label_semantics": "binary soluble protein production after an E. coli screen/purification-stage proxy; see source README and paper",
        "prospective_label_rule": "experiment_2 is exactly 'Passed' => 1; every other recorded outcome => 0 (49/97 positive, matching paper pass count)",
        "official_split_order_for_overlap_removal": ["TRAIN", "VALIDATION", "TEST"],
        "source_hashes": {
            "official_labels": sha256_file(args.official_labels.resolve()),
            "official_fasta": sha256_file(args.official_fasta.resolve()),
            "prospective_labels": sha256_file(args.prospective_labels.resolve()),
            "prospective_fasta": sha256_file(args.prospective_fasta.resolve()),
        },
        "official_counts": counts,
        "filters": {**filters, "PROSPECTIVE": prospective_filter},
        "outputs": {
            "official": write_rows(official_kept, "official", output_root),
            "prospective": write_rows(prospective_kept, "prospective", output_root),
        },
    }
    manifest_path = output_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
