from __future__ import annotations

import argparse
import csv
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Iterator


STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    record_id: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if record_id is not None:
                    yield record_id, "".join(chunks).upper()
                record_id = line[1:].split()[0]
                chunks = []
            else:
                if record_id is None:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                chunks.append(line)
    if record_id is not None:
        yield record_id, "".join(chunks).upper()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    project_root = Path(__file__).resolve().parents[1]
    config_path = Path(args.config).resolve()
    with config_path.open("r", encoding="utf-8") as handle:
        config = json.load(handle)
    output_fasta = (project_root / config["output_fasta"]).resolve()
    mapping_csv = output_fasta.with_suffix(".mapping.csv")
    manifest_json = output_fasta.with_suffix(".manifest.json")
    outputs = [output_fasta, mapping_csv, manifest_json]
    if any(path.exists() for path in outputs) and not args.force:
        raise FileExistsError("Reference outputs already exist; use --force explicitly")
    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    selected: list[dict[str, str | int]] = []
    global_sequences: set[str] = set()
    source_manifests: list[dict[str, object]] = []
    for source in config["strata"]:
        source_path = (project_root / source["path"]).resolve()
        records = list(read_fasta(source_path))
        invalid = [
            record_id
            for record_id, sequence in records
            if not sequence or set(sequence) - STANDARD_AA
        ]
        valid = [
            (record_id, sequence)
            for record_id, sequence in records
            if sequence and not (set(sequence) - STANDARD_AA)
        ]
        valid.sort(
            key=lambda item: (
                hashlib.sha256(item[1].encode("utf-8")).hexdigest(),
                item[0],
            )
        )
        requested = int(source["sample_count"])
        accepted = 0
        exact_duplicates = 0
        for source_id, sequence in valid:
            if sequence in global_sequences:
                exact_duplicates += 1
                continue
            if accepted >= requested:
                break
            global_sequences.add(sequence)
            accepted += 1
            reference_id = f"{source['stratum']}-{accepted:05d}"
            selected.append(
                {
                    "reference_id": reference_id,
                    "stratum": source["stratum"],
                    "source_record_id": source_id,
                    "sequence": sequence,
                    "sequence_sha256": hashlib.sha256(
                        sequence.encode("utf-8")
                    ).hexdigest(),
                }
            )
        source_manifests.append(
            {
                "stratum": source["stratum"],
                "source_path": str(source_path),
                "source_sha256": sha256_file(source_path),
                "source_url": source["source_url"],
                "molecular_format": source["molecular_format"],
                "available_records": len(records),
                "invalid_records": len(invalid),
                "exact_duplicates_skipped": exact_duplicates,
                "requested_records": requested,
                "selected_records": accepted,
                "selection_method": "sort_by_sequence_sha256_then_source_id",
            }
        )

    with output_fasta.open("w", encoding="utf-8", newline="\n") as handle:
        for item in selected:
            handle.write(f">{item['reference_id']} stratum={item['stratum']}\n")
            sequence = str(item["sequence"])
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")
    with mapping_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "reference_id",
                "stratum",
                "source_record_id",
                "sequence_sha256",
            ],
        )
        writer.writeheader()
        for item in selected:
            writer.writerow({key: item[key] for key in writer.fieldnames})
    manifest = {
        "created_at_utc": datetime.now(UTC).isoformat(),
        "purpose": "ESM-C shadow reference distribution; not biological ground truth",
        "config_path": str(config_path),
        "config_sha256": sha256_file(config_path),
        "script_path": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "output_fasta": str(output_fasta),
        "output_fasta_sha256": sha256_file(output_fasta),
        "mapping_csv": str(mapping_csv),
        "mapping_csv_sha256": sha256_file(mapping_csv),
        "record_count": len(selected),
        "strata": source_manifests,
        "limitations": [
            "Naturalness is not expression, developability, or immunogenicity.",
            "TNP repository subsets may overlap with data used by specialist baselines.",
            "This deterministic subset is for calibration prototyping, not population prevalence.",
        ],
    }
    with manifest_json.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print(json.dumps({"record_count": len(selected), "manifest": str(manifest_json)}))


if __name__ == "__main__":
    main()
