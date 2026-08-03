from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np


CHECKPOINT_BYTES = 2_300_275_866
CHECKPOINT_SHA256 = "8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324"
D_MODEL = 1152
N_HEADS = 18
N_LAYERS = 36
PARAMETER_COUNT = 575_036_992
STATE_DICT_TENSORS = 368
CACHE_SCHEMA_VERSION = 1
RUNNER_SEMANTICS_VERSION = "0.1.0"


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _atomic_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    os.replace(temporary, path)


def _atomic_npz(path: Path, **arrays: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.stem}.tmp-{os.getpid()}.npz")
    np.savez_compressed(temporary, **arrays)
    os.replace(temporary, path)


def _unwrap_state_dict(raw: Any) -> dict[str, Any]:
    if not isinstance(raw, dict):
        raise TypeError("Checkpoint is not a state dictionary")
    for wrapper_key in ("state_dict", "model_state_dict"):
        wrapped = raw.get(wrapper_key)
        if isinstance(wrapped, dict):
            raw = wrapped
            break
    if all(str(key).startswith("module.") for key in raw):
        raw = {str(key)[7:]: value for key, value in raw.items()}
    if not raw or not all(hasattr(value, "shape") for value in raw.values()):
        raise TypeError("Checkpoint contains non-tensor values")
    return {str(key): value for key, value in raw.items()}


def _verify_checkpoint(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"ESM-C checkpoint is missing: {path}")
    actual_bytes = path.stat().st_size
    if actual_bytes != CHECKPOINT_BYTES:
        raise RuntimeError(
            f"Checkpoint bytes={actual_bytes}; expected {CHECKPOINT_BYTES}"
        )
    actual_sha256 = _sha256_file(path)
    if actual_sha256 != CHECKPOINT_SHA256:
        raise RuntimeError(
            f"Checkpoint SHA256={actual_sha256}; expected {CHECKPOINT_SHA256}"
        )
    return {
        "checkpoint": str(path),
        "checkpoint_bytes": actual_bytes,
        "checkpoint_sha256": actual_sha256,
    }


def _load_model(
    checkpoint: Path,
    device: str,
    dtype: Any,
    use_flash_attn: bool,
) -> tuple[Any, dict[str, Any]]:
    import torch
    from esm.models.esmc import ESMC
    from esm.tokenization import get_esmc_model_tokenizers
    model = ESMC(
        d_model=D_MODEL,
        n_heads=N_HEADS,
        n_layers=N_LAYERS,
        tokenizer=get_esmc_model_tokenizers(),
        use_flash_attn=use_flash_attn,
    ).eval()
    try:
        raw = torch.load(checkpoint, map_location="cpu", weights_only=True)
    except TypeError:
        raw = torch.load(checkpoint, map_location="cpu")
    state_dict = _unwrap_state_dict(raw)
    model_state = model.state_dict()
    missing = sorted(set(model_state) - set(state_dict))
    unexpected = sorted(set(state_dict) - set(model_state))
    shape_mismatches = sorted(
        key
        for key in set(model_state) & set(state_dict)
        if tuple(model_state[key].shape) != tuple(state_dict[key].shape)
    )
    if missing or unexpected or shape_mismatches:
        raise RuntimeError(
            "Checkpoint architecture mismatch: "
            f"missing={len(missing)}, unexpected={len(unexpected)}, "
            f"shape_mismatches={len(shape_mismatches)}"
        )
    if len(state_dict) != STATE_DICT_TENSORS:
        raise RuntimeError(
            f"Checkpoint tensors={len(state_dict)}; expected {STATE_DICT_TENSORS}"
        )
    parameters = int(sum(parameter.numel() for parameter in model.parameters()))
    if parameters != PARAMETER_COUNT:
        raise RuntimeError(
            f"Constructed parameters={parameters}; expected {PARAMETER_COUNT}"
        )
    model.load_state_dict(state_dict, strict=True)
    del raw, state_dict
    model = model.to(device=device, dtype=dtype).eval()
    model.requires_grad_(False)
    return model, {
        "model_family": "ESM-C",
        "model_size": "600M",
        "architecture_version": "2024-12",
        "model_revision": "esmc_600m_2024_12_v0",
        "d_model": D_MODEL,
        "n_heads": N_HEADS,
        "n_layers": N_LAYERS,
        "parameter_count": parameters,
        "state_dict_tensors": STATE_DICT_TENSORS,
        "frozen": True,
        "device": device,
        "dtype": str(dtype).replace("torch.", ""),
        "flash_attention_active": bool(getattr(model, "_use_flash_attn", False)),
    }


def _cache_key(sequence_sha256: str, parameters: dict[str, Any]) -> str:
    mathematical_parameters = {
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "runner_semantics_version": RUNNER_SEMANTICS_VERSION,
        "checkpoint_sha256": CHECKPOINT_SHA256,
        "sequence_sha256": sequence_sha256,
        "pll_mode": parameters.get("pll_mode", "masked_marginal"),
        "layer": parameters.get("layer", 27),
        "pooling": parameters.get("pooling", "mean_non_special_residues"),
        "dtype": parameters.get("dtype", "bfloat16"),
    }
    serialized = json.dumps(
        mathematical_parameters, ensure_ascii=True, sort_keys=True
    ).encode("utf-8")
    return hashlib.sha256(serialized).hexdigest()


def _valid_residue_positions(tokens: torch.Tensor, tokenizer: Any) -> list[int]:
    special_ids = {int(token_id) for token_id in tokenizer.all_special_ids}
    return [
        index
        for index, token_id in enumerate(tokens[0].tolist())
        if int(token_id) not in special_ids
    ]


def _evaluate_sequence(
    model: Any,
    sequence: str,
    sequence_sha256: str,
    parameters: dict[str, Any],
    model_metadata: dict[str, Any],
    cache_json: Path,
    cache_npz: Path,
) -> dict[str, Any]:
    import torch
    layer = parameters.get("layer", 27)
    pll_batch_size = int(parameters.get("pll_batch_size", 128))
    if layer != "final" and not 0 <= int(layer) < N_LAYERS:
        raise ValueError(f"layer must be final or 0..{N_LAYERS - 1}")
    if pll_batch_size < 1:
        raise ValueError("pll_batch_size must be positive")
    if parameters.get("pll_mode", "masked_marginal") != "masked_marginal":
        raise ValueError("Only masked_marginal PLL is implemented")

    tokenizer = model.tokenizer
    tokens = model._tokenize([sequence])
    residue_positions = _valid_residue_positions(tokens, tokenizer)
    if len(residue_positions) != len(sequence):
        raise RuntimeError(
            f"Tokenized residues={len(residue_positions)}; sequence length={len(sequence)}"
        )

    with torch.inference_mode():
        output = model(sequence_tokens=tokens)
    hidden = output.embeddings if layer == "final" else output.hidden_states[int(layer)]
    if hidden is None:
        raise RuntimeError(f"ESM-C did not return hidden state {layer}")
    position_tensor = torch.tensor(
        residue_positions, device=hidden.device, dtype=torch.long
    )
    embedding = hidden[0, position_tensor].float().mean(dim=0).cpu().numpy()
    del output, hidden

    log_probabilities: list[torch.Tensor] = []
    mask_token_id = int(tokenizer.mask_token_id)
    for start in range(0, len(residue_positions), pll_batch_size):
        positions = residue_positions[start : start + pll_batch_size]
        row_count = len(positions)
        masked_tokens = tokens.repeat(row_count, 1)
        rows = torch.arange(row_count, device=tokens.device)
        columns = torch.tensor(positions, device=tokens.device, dtype=torch.long)
        targets = masked_tokens[rows, columns].clone()
        masked_tokens[rows, columns] = mask_token_id
        with torch.inference_mode():
            masked_output = model(sequence_tokens=masked_tokens)
            selected = torch.log_softmax(
                masked_output.sequence_logits.float(), dim=-1
            )[rows, columns, targets]
        log_probabilities.append(selected.cpu())
        del masked_output, masked_tokens
    residue_log_probabilities = torch.cat(log_probabilities).numpy().astype(np.float32)
    pll_per_residue = float(np.mean(residue_log_probabilities))
    minimum = float(np.min(residue_log_probabilities))
    anomaly_top_k = min(
        len(sequence), max(1, int(parameters.get("anomaly_top_k", 10)))
    )
    anomaly_indices = np.argsort(residue_log_probabilities)[:anomaly_top_k]
    anomaly_map = [
        {
            "position_1_based": int(index) + 1,
            "residue": sequence[int(index)],
            "log_probability": round(float(residue_log_probabilities[int(index)]), 6),
        }
        for index in anomaly_indices
    ]
    _atomic_npz(
        cache_npz,
        embedding=embedding.astype(np.float32),
        residue_log_probabilities=residue_log_probabilities,
    )
    cached = {
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "candidate_sequence_sha256": sequence_sha256,
        "status": "WARNING",
        "scores": {
            "pll_per_residue": pll_per_residue,
            "minimum_residue_log_probability": minimum,
            "vhh_plausibility_percentile": None,
            "vhh_embedding_ood_risk": None,
            "low_likelihood_residue_fraction": None,
        },
        "flags": ["uncalibrated_reference_distribution_missing"],
        "evidence": {
            "output_semantics": (
                "Masked-marginal sequence plausibility only; not expression, "
                "developability, humanness, affinity, or immunogenicity."
            ),
            "calibration_state": "uncalibrated",
            "reference_stratum": None,
            "pll_mode": "masked_marginal",
            "residue_anomaly_map": anomaly_map,
            "sequence_length": len(sequence),
            "embedding_dimension": int(embedding.shape[0]),
            "embedding_pooling": "mean_non_special_residues",
            "embedding_layer": layer,
            "embedding_artifact": str(cache_npz),
            "model": model_metadata,
        },
        "artifacts": [str(cache_json), str(cache_npz)],
        "message": (
            "ESM-C sequence evidence computed. Reference percentiles and OOD "
            "risk remain unavailable until a provenance-controlled reference "
            "set is fitted."
        ),
    }
    _atomic_json(cache_json, cached)
    return cached


def _read_cache(
    cache_json: Path,
    cache_npz: Path,
    sequence_sha256: str,
) -> dict[str, Any] | None:
    if not cache_json.is_file() or not cache_npz.is_file():
        return None
    try:
        with cache_json.open("r", encoding="utf-8") as handle:
            cached = json.load(handle)
    except (OSError, json.JSONDecodeError):
        return None
    if (
        cached.get("cache_schema_version") != CACHE_SCHEMA_VERSION
        or cached.get("candidate_sequence_sha256") != sequence_sha256
    ):
        return None
    return cached


def _calibrate_from_reference(
    reference: Any,
    embedding: np.ndarray,
    residue_log_probabilities: np.ndarray,
    pll_per_residue: float,
) -> dict[str, float]:
    natural_embeddings = reference["natural_embeddings"].astype(np.float32)
    natural_plls = reference["natural_plls"].astype(np.float32)
    loo_distances = reference["natural_loo_cosine_distances"].astype(np.float32)
    threshold = float(reference["residue_log_probability_threshold"][0])
    embedding_norm = float(np.linalg.norm(embedding))
    reference_norms = np.linalg.norm(natural_embeddings, axis=1)
    if embedding_norm == 0 or np.any(reference_norms == 0):
        raise ValueError("A zero embedding cannot be calibrated")
    cosine_distances = 1.0 - (
        natural_embeddings @ embedding / (reference_norms * embedding_norm)
    )
    nearest_distance = float(np.min(cosine_distances))
    return {
        "vhh_plausibility_percentile": float(
            100.0 * np.mean(natural_plls <= pll_per_residue)
        ),
        "vhh_embedding_ood_risk": float(
            100.0 * np.mean(loo_distances <= nearest_distance)
        ),
        "nearest_natural_vhh_cosine_distance": nearest_distance,
        "low_likelihood_residue_fraction": float(
            np.mean(residue_log_probabilities < threshold)
        ),
        "residue_log_probability_threshold": threshold,
    }


def _load_task_heads(
    specifications: Any, parameters: dict[str, Any]
) -> dict[str, dict[str, Any]]:
    if specifications is None:
        return {}
    if not isinstance(specifications, dict):
        raise ValueError("paths.task_heads must be an object")
    loaded: dict[str, dict[str, Any]] = {}
    for name, specification in specifications.items():
        if not isinstance(specification, dict):
            raise ValueError(f"Task-head specification must be an object: {name}")
        artifact = Path(str(specification["artifact"])).resolve()
        expected_sha256 = str(specification["sha256"]).lower()
        if not artifact.is_file():
            raise FileNotFoundError(f"ESM-C task head is missing: {artifact}")
        actual_sha256 = _sha256_file(artifact)
        if actual_sha256 != expected_sha256:
            raise RuntimeError(
                f"Task-head SHA256 mismatch for {name}: "
                f"actual={actual_sha256} expected={expected_sha256}"
            )
        payload = json.loads(artifact.read_text(encoding="utf-8"))
        contract = payload.get("feature_contract", {})
        if (
            contract.get("checkpoint_sha256") != CHECKPOINT_SHA256
            or contract.get("layer") != int(parameters.get("layer", 27))
            or contract.get("pooling") != "mean_non_special_residues"
            or contract.get("dimension") != D_MODEL
        ):
            raise RuntimeError(f"Task-head feature contract mismatch for {name}")
        loaded[name] = {
            "artifact": str(artifact),
            "artifact_sha256": actual_sha256,
            "payload": payload,
        }
    return loaded


def _sigmoid(value: float) -> float:
    if value >= 0:
        return float(1.0 / (1.0 + np.exp(-value)))
    exponential = float(np.exp(value))
    return exponential / (1.0 + exponential)


def _empirical_p_value(nonconformity: np.ndarray, value: float) -> float:
    return float((1 + np.sum(nonconformity >= value)) / (len(nonconformity) + 1))


def _standardized_linear_prediction(payload: dict[str, Any], embedding: np.ndarray) -> float:
    model = payload["model"]
    mean = np.asarray(model["scaler_mean"], dtype=np.float32)
    scale = np.asarray(model["scaler_scale"], dtype=np.float32)
    coefficient = np.asarray(model["coefficient"], dtype=np.float32)
    if mean.shape != (D_MODEL,) or scale.shape != (D_MODEL,) or coefficient.shape != (D_MODEL,):
        raise RuntimeError("Task-head linear parameter dimension mismatch")
    if np.any(scale <= 0):
        raise RuntimeError("Task-head scaler contains a non-positive scale")
    standardized = (embedding.astype(np.float32) - mean) / scale
    return float(standardized @ coefficient + float(model["intercept"]))


def _apply_task_heads(
    loaded: dict[str, dict[str, Any]], embedding: np.ndarray
) -> tuple[dict[str, float], dict[str, Any], list[str]]:
    scores: dict[str, float] = {}
    evidence: dict[str, Any] = {}
    flags: list[str] = []
    for name, item in loaded.items():
        payload = item["payload"]
        task = str(payload.get("task", ""))
        raw_prediction = _standardized_linear_prediction(payload, embedding)
        head_evidence: dict[str, Any] = {
            "head_id": payload.get("head_id"),
            "artifact": item["artifact"],
            "artifact_sha256": item["artifact_sha256"],
            "task": task,
            "target_domain_warning": payload.get("target_domain_warning"),
            "label_warning": payload.get("label_warning"),
        }
        if task == "predicted_apparent_tm_c":
            half_width = float(payload["uncertainty"]["half_width_c"])
            scores.update(
                {
                    "predicted_apparent_tm_c": raw_prediction,
                    "predicted_apparent_tm_pi90_low_c": raw_prediction - half_width,
                    "predicted_apparent_tm_pi90_high_c": raw_prediction + half_width,
                }
            )
            head_evidence["prediction"] = {
                "state": "ESTIMATE_WITH_WIDE_INTERVAL",
                "predicted_apparent_tm_c": raw_prediction,
                "pi90_low_c": raw_prediction - half_width,
                "pi90_high_c": raw_prediction + half_width,
                "external_observed_coverage": payload["uncertainty"].get(
                    "external_observed_coverage"
                ),
            }
        elif task in {
            "vhh_source_domain_probability",
            "general_protein_ecoli_expression_probability",
        }:
            probability = _sigmoid(raw_prediction)
            decision = payload["three_state_decision"]
            alpha = float(decision["alpha"])
            if task == "vhh_source_domain_probability":
                nc0 = np.asarray(decision["nonconformity_human_vh"], dtype=np.float32)
                nc1 = np.asarray(decision["nonconformity_vhh"], dtype=np.float32)
                p0 = _empirical_p_value(nc0, probability)
                p1 = _empirical_p_value(nc1, 1.0 - probability)
                state = (
                    "VHH_LIKE"
                    if p1 > alpha and p0 <= alpha
                    else "HUMAN_VH_LIKE"
                    if p0 > alpha and p1 <= alpha
                    else "UNKNOWN"
                )
                scores.update(
                    {
                        "vhh_source_domain_probability": probability,
                        "human_vh_domain_conformal_p_value": p0,
                        "vhh_domain_conformal_p_value": p1,
                    }
                )
                if state == "UNKNOWN":
                    flags.append("source_domain_head_unknown")
                head_evidence["prediction"] = {
                    "state": state,
                    "probability": probability,
                    "p_value_human_vh": p0,
                    "p_value_vhh": p1,
                }
            else:
                nc0 = np.asarray(decision["nonconformity_failed"], dtype=np.float32)
                nc1 = np.asarray(decision["nonconformity_expressible"], dtype=np.float32)
                p0 = _empirical_p_value(nc0, probability)
                p1 = _empirical_p_value(nc1, 1.0 - probability)
                state = (
                    "LIKELY_EXPRESSIBLE"
                    if p1 > alpha and p0 <= alpha
                    else "LIKELY_FAILED"
                    if p0 > alpha and p1 <= alpha
                    else "UNKNOWN"
                )
                scores.update(
                    {
                        "general_protein_ecoli_expression_transfer_probability": probability,
                        "expression_failed_conformal_p_value": p0,
                        "expression_expressible_conformal_p_value": p1,
                    }
                )
                if state != "LIKELY_EXPRESSIBLE":
                    flags.append("expression_transfer_head_not_confidently_expressible")
                head_evidence["prediction"] = {
                    "state": state,
                    "probability": probability,
                    "p_value_failed": p0,
                    "p_value_expressible": p1,
                }
        else:
            raise RuntimeError(f"Unsupported ESM-C task-head task: {task}")
        evidence[name] = head_evidence
    return scores, evidence, flags


def run_batch(request_path: Path, response_path: Path) -> None:
    import torch
    with request_path.open("r", encoding="utf-8") as handle:
        request = json.load(handle)
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("Batch request requires a non-empty candidates array")
    model_spec = request["model"]
    parameters = dict(model_spec.get("parameters", {}))
    paths = dict(model_spec.get("paths", {}))
    checkpoint = Path(str(paths["checkpoint"])).resolve()
    cache_root = Path(str(paths["cache_root"])).resolve()
    cache_root.mkdir(parents=True, exist_ok=True)
    reference_artifact_value = paths.get("reference_artifact")
    reference_manifest_value = paths.get("reference_manifest")
    reference = None
    reference_metadata: dict[str, Any] | None = None
    if reference_artifact_value:
        reference_artifact = Path(str(reference_artifact_value)).resolve()
        if not reference_artifact.is_file():
            raise FileNotFoundError(
                f"ESM-C reference artifact is missing: {reference_artifact}"
            )
        reference = np.load(reference_artifact, allow_pickle=False)
        reference_metadata = {
            "artifact": str(reference_artifact),
            "artifact_sha256": _sha256_file(reference_artifact),
        }
        if reference_manifest_value:
            reference_manifest = Path(str(reference_manifest_value)).resolve()
            reference_metadata.update(
                {
                    "manifest": str(reference_manifest),
                    "manifest_sha256": _sha256_file(reference_manifest),
                }
            )
    task_heads = _load_task_heads(paths.get("task_heads"), parameters)

    checkpoint_metadata = _verify_checkpoint(checkpoint)
    dtype_name = str(parameters.get("dtype", "bfloat16"))
    dtype_map = {
        "bfloat16": torch.bfloat16,
        "float16": torch.float16,
        "float32": torch.float32,
    }
    if dtype_name not in dtype_map:
        raise ValueError(f"Unsupported dtype: {dtype_name}")
    requested_device = str(parameters.get("device", "cuda"))
    device = "cuda" if requested_device == "auto" else requested_device
    if device.startswith("cuda") and not torch.cuda.is_available():
        raise RuntimeError("CUDA is required for this ESM-C 600M experiment")

    prepared: list[tuple[dict[str, Any], str, Path, Path, dict[str, Any] | None]] = []
    hits = 0
    for candidate in candidates:
        candidate_id = str(candidate["candidate_id"])
        sequence = str(candidate["sequence"]).upper()
        sequence_sha256 = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
        key = _cache_key(sequence_sha256, parameters)
        cache_json = cache_root / key[:2] / f"{key}.json"
        cache_npz = cache_root / key[:2] / f"{key}.npz"
        cached = _read_cache(cache_json, cache_npz, sequence_sha256)
        hits += int(cached is not None)
        prepared.append(
            (
                {"candidate_id": candidate_id, "sequence": sequence},
                sequence_sha256,
                cache_json,
                cache_npz,
                cached,
            )
        )

    model: Any | None = None
    model_metadata: dict[str, Any] = {
        "model_family": "ESM-C",
        "model_size": "600M",
        "architecture_version": "2024-12",
        "model_revision": "esmc_600m_2024_12_v0",
        **checkpoint_metadata,
    }
    load_seconds = 0.0
    if hits < len(prepared):
        load_started = time.perf_counter()
        model, loaded_metadata = _load_model(
            checkpoint,
            device,
            dtype_map[dtype_name],
            bool(parameters.get("use_flash_attn", False)),
        )
        model_metadata.update(loaded_metadata)
        load_seconds = time.perf_counter() - load_started
        if device.startswith("cuda"):
            torch.cuda.reset_peak_memory_stats()

    inference_started = time.perf_counter()
    results: dict[str, dict[str, Any]] = {}
    misses = 0
    errors = 0
    for candidate, digest, cache_json, cache_npz, cached in prepared:
        candidate_id = candidate["candidate_id"]
        was_cache_hit = cached is not None
        try:
            if cached is None:
                if model is None:
                    raise RuntimeError("Model was not loaded for a cache miss")
                cached = _evaluate_sequence(
                    model,
                    candidate["sequence"],
                    digest,
                    parameters,
                    model_metadata,
                    cache_json,
                    cache_npz,
                )
                misses += 1
            response = dict(cached)
            response["candidate_sequence_sha256"] = digest
            evidence = dict(response.get("evidence", {}))
            evidence["cache_hit"] = was_cache_hit
            if reference is not None:
                with np.load(cache_npz, allow_pickle=False) as arrays:
                    calibrated = _calibrate_from_reference(
                        reference,
                        arrays["embedding"].astype(np.float32),
                        arrays["residue_log_probabilities"].astype(np.float32),
                        float(response["scores"]["pll_per_residue"]),
                    )
                scores = dict(response.get("scores", {}))
                scores.update(
                    {
                        key: calibrated[key]
                        for key in (
                            "vhh_plausibility_percentile",
                            "vhh_embedding_ood_risk",
                            "low_likelihood_residue_fraction",
                        )
                    }
                )
                response["scores"] = scores
                evidence.update(
                    {
                        "calibration_state": "empirical_reference_v1",
                        "reference_stratum": "natural_camelid_vhh",
                        "reference": reference_metadata,
                        "nearest_natural_vhh_cosine_distance": calibrated[
                            "nearest_natural_vhh_cosine_distance"
                        ],
                        "residue_log_probability_threshold": calibrated[
                            "residue_log_probability_threshold"
                        ],
                    }
                )
                flags = [
                    flag
                    for flag in response.get("flags", [])
                    if flag != "uncalibrated_reference_distribution_missing"
                ]
                if calibrated["vhh_embedding_ood_risk"] >= 99.0:
                    flags.append("high_embedding_ood_risk_empirical_99pct")
                response["flags"] = flags
                response["status"] = "WARNING" if flags else "PASS"
                response["message"] = (
                    "ESM-C sequence evidence calibrated against empirical "
                    "natural-camelid-VHH reference statistics. These scores "
                    "remain plausibility/OOD evidence, not biological properties."
                )
            if task_heads:
                with np.load(cache_npz, allow_pickle=False) as arrays:
                    task_scores, task_evidence, task_flags = _apply_task_heads(
                        task_heads, arrays["embedding"].astype(np.float32)
                    )
                scores = dict(response.get("scores", {}))
                scores.update(task_scores)
                response["scores"] = scores
                evidence["task_heads"] = task_evidence
                flags = list(response.get("flags", []))
                flags.extend(flag for flag in task_flags if flag not in flags)
                response["flags"] = flags
                response["status"] = "WARNING" if flags else "PASS"
            response["evidence"] = evidence
            results[candidate_id] = response
        except Exception as exc:
            errors += 1
            results[candidate_id] = {
                "candidate_sequence_sha256": digest,
                "status": "ERROR",
                "scores": {},
                "flags": ["esmc_candidate_inference_error"],
                "evidence": {
                    "cache_hit": False,
                    "error_type": type(exc).__name__,
                    "output_semantics": "No biological score was produced.",
                },
                "artifacts": [],
                "message": f"{type(exc).__name__}: {exc}",
            }
    if device.startswith("cuda"):
        torch.cuda.synchronize()
        peak_memory_bytes = int(torch.cuda.max_memory_allocated()) if model else 0
    else:
        peak_memory_bytes = 0
    inference_seconds = time.perf_counter() - inference_started
    batch_evidence = {
        "created_at_utc": datetime.now(UTC).isoformat(),
        "candidate_count": len(candidates),
        "cache_hits": hits,
        "cache_misses": misses,
        "candidate_errors": errors,
        "checkpoint": checkpoint_metadata,
        "model": model_metadata,
        "model_load_seconds": round(load_seconds, 6),
        "inference_seconds": round(inference_seconds, 6),
        "peak_cuda_memory_bytes": peak_memory_bytes,
        "python_version": platform.python_version(),
        "torch_version": torch.__version__,
        "esm_version": __import__("esm").__version__,
        "numpy_version": np.__version__,
        "local_inference_only": True,
        "external_sequence_upload": False,
        "reference": reference_metadata,
        "task_heads": {
            name: {
                "head_id": item["payload"].get("head_id"),
                "artifact": item["artifact"],
                "artifact_sha256": item["artifact_sha256"],
            }
            for name, item in task_heads.items()
        },
    }
    if reference is not None:
        reference.close()
    _atomic_json(
        response_path,
        {"results": results, "batch_evidence": batch_evidence},
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch-request", required=True)
    parser.add_argument("--batch-response", required=True)
    args = parser.parse_args()
    run_batch(Path(args.batch_request), Path(args.batch_response))


if __name__ == "__main__":
    main()
