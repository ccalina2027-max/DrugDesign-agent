#!/usr/bin/env python3
"""Extract frozen ESM-C embeddings with a content-addressed local cache.

This utility intentionally does not calculate masked-marginal PLL. It is for
supervised public-data task heads; candidate shadow evaluation continues to use
the stricter sequence-risk runner.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np

from drug_agent_vhh.runners.esmc_sequence_risk_runner import (
    CHECKPOINT_SHA256,
    D_MODEL,
    _load_model,
    _verify_checkpoint,
)


AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def atomic_npz(path: Path, **arrays: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.stem}.tmp-{os.getpid()}.npz")
    np.savez_compressed(temporary, **arrays)
    os.replace(temporary, path)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    record_id: str | None = None
    chunks: list[str] = []

    def commit() -> None:
        if record_id is None:
            return
        sequence = "".join(chunks).replace(" ", "").upper()
        invalid = sorted(set(sequence) - AA)
        if not sequence or invalid:
            raise ValueError(f"{record_id}: invalid residues={invalid}")
        records.append((record_id, sequence))

    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            commit()
            record_id = line[1:].split()[0]
            if not record_id:
                raise ValueError("Empty FASTA identifier")
            chunks = []
        elif record_id is None:
            raise ValueError("FASTA sequence appears before first header")
        else:
            chunks.append(line)
    commit()
    identifiers = [record[0] for record in records]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("Duplicate FASTA identifiers")
    return records


def cache_key(sequence_sha256: str, layer: int) -> str:
    payload = {
        "schema_version": 1,
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "sequence_sha256": sequence_sha256,
        "layer": layer,
        "pooling": "mean_non_special_residues",
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("ascii")).hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--cache-root", type=Path, required=True)
    parser.add_argument("--layer", type=int, default=27)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--max-batch-tokens", type=int, default=8192)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--dtype", choices=("bfloat16", "float32"), default="bfloat16")
    args = parser.parse_args()
    if not 0 <= args.layer < 36:
        raise ValueError("--layer must be 0..35")
    if args.batch_size < 1:
        raise ValueError("--batch-size must be positive")
    if args.max_batch_tokens < 4:
        raise ValueError("--max-batch-tokens must be at least 4")

    import torch

    started = time.perf_counter()
    input_path = args.input.resolve()
    output_path = args.output.resolve()
    checkpoint = args.checkpoint.resolve()
    cache_root = args.cache_root.resolve()
    records = read_fasta(input_path)
    checkpoint_evidence = _verify_checkpoint(checkpoint)
    dtype = torch.bfloat16 if args.dtype == "bfloat16" else torch.float32

    results: dict[str, dict[str, object]] = {}
    misses: list[tuple[str, str, str, Path]] = []
    for record_id, sequence in records:
        sequence_sha256 = hashlib.sha256(sequence.encode("ascii")).hexdigest()
        key = cache_key(sequence_sha256, args.layer)
        artifact = cache_root / key[:2] / f"{key}.npz"
        if artifact.is_file():
            try:
                with np.load(artifact, allow_pickle=False) as arrays:
                    embedding = arrays["embedding"]
                    cached_sha = str(arrays["sequence_sha256"].item())
                if embedding.shape != (D_MODEL,) or cached_sha != sequence_sha256:
                    raise ValueError("cache validation mismatch")
                results[record_id] = {
                    "status": "PASS",
                    "sequence_sha256": sequence_sha256,
                    "sequence_length": len(sequence),
                    "embedding_artifact": str(artifact),
                    "cache_hit": True,
                }
                continue
            except Exception:
                pass
        misses.append((record_id, sequence, sequence_sha256, artifact))

    model = None
    model_metadata: dict[str, object] = {}
    load_seconds = 0.0
    if misses:
        load_started = time.perf_counter()
        model, model_metadata = _load_model(checkpoint, args.device, dtype, False)
        load_seconds = time.perf_counter() - load_started
        special_ids = {int(token_id) for token_id in model.tokenizer.all_special_ids}
        sorted_misses = sorted(misses, key=lambda item: (len(item[1]), item[0]))
        batches: list[list[tuple[str, str, str, Path]]] = []
        start = 0
        while start < len(sorted_misses):
            batch = [sorted_misses[start]]
            start += 1
            while start < len(sorted_misses) and len(batch) < args.batch_size:
                next_item = sorted_misses[start]
                projected_tokens = (len(next_item[1]) + 2) * (len(batch) + 1)
                if projected_tokens > args.max_batch_tokens:
                    break
                batch.append(next_item)
                start += 1
            batches.append(batch)
        for batch in batches:
            try:
                sequences = [item[1] for item in batch]
                tokens = model._tokenize(sequences)
                with torch.inference_mode():
                    output = model(sequence_tokens=tokens)
                hidden = output.hidden_states[args.layer]
                if hidden is None:
                    raise RuntimeError(f"ESM-C did not return hidden state {args.layer}")
                for row_index, (record_id, sequence, sequence_sha256, artifact) in enumerate(batch):
                    positions = [
                        index
                        for index, token_id in enumerate(tokens[row_index].tolist())
                        if int(token_id) not in special_ids
                    ]
                    if len(positions) != len(sequence):
                        raise RuntimeError(
                            f"{record_id}: token residues={len(positions)} sequence={len(sequence)}"
                        )
                    embedding = (
                        hidden[row_index, positions].float().mean(dim=0).cpu().numpy().astype(np.float32)
                    )
                    atomic_npz(
                        artifact,
                        embedding=embedding,
                        sequence_sha256=np.asarray(sequence_sha256),
                        checkpoint_sha256=np.asarray(CHECKPOINT_SHA256),
                        layer=np.asarray(args.layer, dtype=np.int16),
                    )
                    results[record_id] = {
                        "status": "PASS",
                        "sequence_sha256": sequence_sha256,
                        "sequence_length": len(sequence),
                        "embedding_artifact": str(artifact),
                        "cache_hit": False,
                    }
                del output, hidden, tokens
            except Exception as error:
                for record_id, sequence, sequence_sha256, _artifact in batch:
                    results[record_id] = {
                        "status": "ERROR",
                        "sequence_sha256": sequence_sha256,
                        "sequence_length": len(sequence),
                        "error": f"{type(error).__name__}: {error}",
                        "cache_hit": False,
                    }

    ordered_results = {record_id: results[record_id] for record_id, _ in records}
    passed = sum(result["status"] == "PASS" for result in ordered_results.values())
    manifest = {
        "schema_version": 1,
        "semantics": "Frozen ESM-C mean embedding only; no PLL or property prediction",
        "input": str(input_path),
        "input_sha256": sha256_file(input_path),
        "checkpoint": checkpoint_evidence,
        "parameters": {
            "layer": args.layer,
            "pooling": "mean_non_special_residues",
            "batch_size": args.batch_size,
            "max_batch_tokens": args.max_batch_tokens,
            "length_sorted_batches": True,
            "device": args.device,
            "dtype": args.dtype,
            "frozen": True,
        },
        "model": model_metadata,
        "records": len(records),
        "passed": passed,
        "errors": len(records) - passed,
        "cache_hits": len(records) - len(misses),
        "cache_misses": len(misses),
        "model_load_seconds": load_seconds,
        "total_seconds": time.perf_counter() - started,
        "peak_cuda_memory_bytes": int(torch.cuda.max_memory_allocated())
        if args.device.startswith("cuda") and torch.cuda.is_available()
        else 0,
        "results": ordered_results,
    }
    atomic_json(output_path, manifest)
    print(
        json.dumps(
            {
                "output": str(output_path),
                "records": len(records),
                "passed": passed,
                "errors": len(records) - passed,
                "cache_hits": manifest["cache_hits"],
                "cache_misses": manifest["cache_misses"],
                "total_seconds": manifest["total_seconds"],
            },
            sort_keys=True,
        )
    )
    return 0 if passed == len(records) else 2


if __name__ == "__main__":
    raise SystemExit(main())
