from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from datetime import UTC, datetime
from pathlib import Path

import numpy as np


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_npz(path: Path, **arrays: np.ndarray) -> None:
    temporary = path.with_name(f".{path.stem}.tmp-{os.getpid()}.npz")
    np.savez_compressed(temporary, **arrays)
    os.replace(temporary, path)


def normalized_rows(matrix: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("Reference contains a zero embedding")
    return matrix / norms


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-response", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--natural-stratum", default="natural_camelid_vhh")
    parser.add_argument("--residue-tail-percentile", type=float, default=1.0)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    response_path = Path(args.batch_response).resolve()
    mapping_path = Path(args.mapping).resolve()
    output_path = Path(args.output).resolve()
    manifest_path = output_path.with_suffix(".json")
    if (output_path.exists() or manifest_path.exists()) and not args.force:
        raise FileExistsError("Calibration output exists; use --force explicitly")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with response_path.open("r", encoding="utf-8") as handle:
        response = json.load(handle)
    with mapping_path.open("r", encoding="utf-8", newline="") as handle:
        mapping = {row["reference_id"]: row for row in csv.DictReader(handle)}

    embeddings: list[np.ndarray] = []
    plls: list[float] = []
    residue_values: list[np.ndarray] = []
    strata: list[str] = []
    digests: list[str] = []
    errors: list[str] = []
    model_identity: dict[str, object] | None = None
    for reference_id, result in response["results"].items():
        if result.get("status") == "ERROR":
            errors.append(reference_id)
            continue
        row = mapping.get(reference_id)
        if row is None:
            raise KeyError(f"Mapping missing for {reference_id}")
        artifact = Path(result["evidence"]["embedding_artifact"])
        with np.load(artifact, allow_pickle=False) as arrays:
            embedding = arrays["embedding"].astype(np.float32)
            residue_log_probabilities = arrays[
                "residue_log_probabilities"
            ].astype(np.float32)
        identity = result["evidence"]["model"]
        current_identity = {
            key: identity[key]
            for key in (
                "model_family",
                "model_size",
                "architecture_version",
                "model_revision",
                "checkpoint_sha256",
            )
        }
        current_identity["embedding_layer"] = result["evidence"][
            "embedding_layer"
        ]
        if model_identity is None:
            model_identity = current_identity
        elif current_identity != model_identity:
            raise ValueError("Reference results mix incompatible model identities")
        embeddings.append(embedding)
        plls.append(float(result["scores"]["pll_per_residue"]))
        residue_values.append(residue_log_probabilities)
        strata.append(row["stratum"])
        digests.append(row["sequence_sha256"])

    matrix = np.stack(embeddings)
    pll_array = np.asarray(plls, dtype=np.float32)
    stratum_array = np.asarray(strata)
    digest_array = np.asarray(digests)
    natural_mask = stratum_array == args.natural_stratum
    natural_embeddings = matrix[natural_mask]
    natural_plls = pll_array[natural_mask]
    if len(natural_embeddings) < 30:
        raise ValueError("At least 30 natural reference sequences are required")
    normalized = normalized_rows(natural_embeddings)
    cosine_distances = 1.0 - normalized @ normalized.T
    np.fill_diagonal(cosine_distances, np.inf)
    natural_loo_distances = np.min(cosine_distances, axis=1).astype(np.float32)
    natural_residue_values = np.concatenate(
        [
            values
            for values, stratum in zip(residue_values, strata)
            if stratum == args.natural_stratum
        ]
    )
    residue_threshold = float(
        np.percentile(natural_residue_values, args.residue_tail_percentile)
    )
    atomic_npz(
        output_path,
        natural_embeddings=natural_embeddings.astype(np.float32),
        natural_plls=natural_plls.astype(np.float32),
        natural_loo_cosine_distances=natural_loo_distances,
        residue_log_probability_threshold=np.asarray(
            [residue_threshold], dtype=np.float32
        ),
    )
    manifest = {
        "created_at_utc": datetime.now(UTC).isoformat(),
        "purpose": "Empirical ESM-C plausibility/OOD calibration; not biological ground truth",
        "calibration_artifact": str(output_path),
        "calibration_artifact_sha256": sha256_file(output_path),
        "batch_response": str(response_path),
        "batch_response_sha256": sha256_file(response_path),
        "mapping": str(mapping_path),
        "mapping_sha256": sha256_file(mapping_path),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "model_identity": model_identity,
        "total_valid_references": len(matrix),
        "reference_errors": errors,
        "stratum_counts": {
            stratum: int(np.sum(stratum_array == stratum))
            for stratum in sorted(set(strata))
        },
        "natural_stratum": args.natural_stratum,
        "natural_reference_count": int(np.sum(natural_mask)),
        "natural_pll_summary": {
            "minimum": float(np.min(natural_plls)),
            "median": float(np.median(natural_plls)),
            "maximum": float(np.max(natural_plls)),
        },
        "natural_loo_cosine_distance_summary": {
            "minimum": float(np.min(natural_loo_distances)),
            "median": float(np.median(natural_loo_distances)),
            "maximum": float(np.max(natural_loo_distances)),
        },
        "residue_tail_percentile": args.residue_tail_percentile,
        "residue_log_probability_threshold": residue_threshold,
        "method": {
            "plausibility_percentile": "empirical CDF of natural VHH PLL; higher is more reference-like",
            "ood_risk": "empirical CDF of natural leave-one-out nearest cosine distance; higher is farther",
            "low_residue_fraction": "fraction below natural residue log-probability tail threshold",
        },
        "limitations": [
            "Empirical percentiles apply only to this deterministic subset.",
            "Nearest-neighbor OOD is marginal and does not guarantee property prediction reliability.",
            "The reference set is not a population-prevalence sample.",
        ],
    }
    with manifest_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    print(json.dumps({"artifact": str(output_path), "manifest": str(manifest_path)}))


if __name__ == "__main__":
    main()
