from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import load_request, write_response


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def _candidate_response(
    sequence_sha256: str,
    probability: float,
    pass_threshold: float,
    checkpoint: Path,
    checkpoint_sha256: str,
    device: str,
) -> dict[str, object]:
    status = "PASS" if probability >= pass_threshold else "WARNING"
    flags = [] if status == "PASS" else ["low_predicted_ecoli_expression_probability"]
    return {
        "candidate_sequence_sha256": sequence_sha256,
        "status": status,
        "scores": {"expression_probability": probability},
        "flags": flags,
        "evidence": {
            "checkpoint": str(checkpoint),
            "checkpoint_sha256": checkpoint_sha256,
            "device": device,
            "host_scope": "E. coli",
            "endpoint": "successful recombinant small-scale soluble protein production",
            "interpretation": (
                "A probability for the RP3Net E. coli benchmark endpoint; "
                "not a universal expression yield."
            ),
        },
        "message": "RP3Net E. coli expression probability was computed.",
    }


def run_batch(request_path: Path, response_path: Path) -> None:
    with request_path.open("r", encoding="utf-8") as handle:
        request = json.load(handle)
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("Batch request requires a non-empty candidates array")
    model_spec = request["model"]
    parameters = model_spec["parameters"]
    thresholds = model_spec["thresholds"]
    checkpoint = Path(model_spec["paths"]["checkpoint"]).resolve()

    import torch
    import RP3Net as rp3

    requested_device = str(parameters.get("device", "auto"))
    device = "cuda:0" if requested_device == "auto" and torch.cuda.is_available() else (
        "cpu" if requested_device == "auto" else requested_device
    )
    if device.startswith("cuda") and not torch.cuda.is_available():
        raise RuntimeError(f"RP3Net requested {device}, but CUDA is not available.")
    checkpoint_sha256 = _sha256(checkpoint)
    load_started = time.perf_counter()
    model = rp3.load_model(rp3.RP3_DEFAULT_CONFIG, str(checkpoint)).to(device)
    model.eval()
    load_seconds = time.perf_counter() - load_started
    sequences = {str(candidate["candidate_id"]): str(candidate["sequence"]).upper() for candidate in candidates}
    if len(sequences) != len(candidates):
        raise ValueError("Duplicate candidate identifiers in RP3Net batch")
    inference_started = time.perf_counter()
    predictions = model.predict(sequences, device=device)
    inference_seconds = time.perf_counter() - inference_started
    pass_threshold = float(thresholds.get("expression_probability_pass", 0.5))
    results: dict[str, object] = {}
    for candidate_id, sequence in sequences.items():
        if candidate_id not in predictions:
            raise RuntimeError(f"RP3Net batch output missing candidate={candidate_id}")
        digest = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
        results[candidate_id] = _candidate_response(
            digest,
            float(predictions[candidate_id]),
            pass_threshold,
            checkpoint,
            checkpoint_sha256,
            device,
        )
    _atomic_json(
        response_path,
        {
            "results": results,
            "batch_evidence": {
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "candidate_count": len(candidates),
                "single_model_load": True,
                "model_load_seconds": load_seconds,
                "inference_seconds": inference_seconds,
                "checkpoint_sha256": checkpoint_sha256,
                "device": device,
                "python_version": platform.python_version(),
                "torch_version": torch.__version__,
                "local_inference_only": True,
            },
        },
    )


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    model_spec = request["model"]
    paths = model_spec["paths"]
    parameters = model_spec["parameters"]
    thresholds = model_spec["thresholds"]
    checkpoint = Path(paths["checkpoint"]).resolve()

    import torch
    import RP3Net as rp3

    requested_device = str(parameters.get("device", "auto"))
    if requested_device == "auto":
        device = "cuda:0" if torch.cuda.is_available() else "cpu"
    else:
        device = requested_device
    if device.startswith("cuda") and not torch.cuda.is_available():
        raise RuntimeError(
            f"RP3Net requested {device}, but CUDA is not available."
        )

    model = rp3.load_model(rp3.RP3_DEFAULT_CONFIG, str(checkpoint))
    model = model.to(device)
    model.eval()
    predictions = model.predict(
        {candidate["candidate_id"]: candidate["sequence"]},
        device=device,
    )
    probability = float(predictions[candidate["candidate_id"]])
    pass_threshold = float(
        thresholds.get("expression_probability_pass", 0.5)
    )
    write_response(
        response_path,
        _candidate_response(
            hashlib.sha256(candidate["sequence"].upper().encode("utf-8")).hexdigest(),
            probability,
            pass_threshold,
            checkpoint,
            _sha256(checkpoint),
            device,
        ),
    )


if __name__ == "__main__":
    if "--batch-request" in sys.argv:
        parser = argparse.ArgumentParser()
        parser.add_argument("--batch-request", required=True)
        parser.add_argument("--batch-response", required=True)
        arguments = parser.parse_args()
        run_batch(Path(arguments.batch_request), Path(arguments.batch_response))
    else:
        main()
