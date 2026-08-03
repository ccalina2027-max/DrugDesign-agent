from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
import tarfile
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

from blocking_proxy import evaluate_blocking_proxy
from common import first_fasta_sequence, write_response
from structure_stability import aggregate_structure_samples


def _prepare_structure_only_cache(cache: Path) -> None:
    """Validate and extract structure assets without affinity weights."""
    tar_mols = cache / "mols.tar"
    confidence_checkpoint = cache / "boltz2_conf.ckpt"
    missing = [
        str(path)
        for path in (tar_mols, confidence_checkpoint)
        if not path.is_file() or path.stat().st_size == 0
    ]
    if missing:
        raise FileNotFoundError(
            "Boltz-2 structure assets are missing or empty: " + ", ".join(missing)
        )
    mols = cache / "mols"
    if not mols.is_dir():
        with tarfile.open(tar_mols, "r") as archive:
            archive.extractall(cache)


def _confidence_flags(
    scores: dict[str, float],
    thresholds: dict[str, object],
) -> list[str]:
    """Legacy single-sample warning helper; not used for ensemble routing."""
    primary = scores.get("confidence_score", scores.get("iptm"))
    if primary is None:
        raise ValueError("No recognized complex confidence score in Boltz output.")
    flags: list[str] = []
    if primary < float(thresholds.get("complex_confidence_warning", 0.5)):
        flags.append("low_complex_confidence")
    interface_iptm = scores.get("iptm")
    if interface_iptm is None:
        flags.append("interface_iptm_unavailable")
    elif interface_iptm < float(
        thresholds.get("interface_iptm_warning", 0.5)
    ):
        flags.append("low_interface_iptm")
    return flags


def _parse_arguments() -> tuple[dict[str, Any], Path, bool]:
    parser = argparse.ArgumentParser()
    parser.add_argument("--request")
    parser.add_argument("--response")
    parser.add_argument("--batch-request")
    parser.add_argument("--batch-response")
    args = parser.parse_args()
    single_mode = bool(args.request or args.response)
    batch_mode = bool(args.batch_request or args.batch_response)
    if single_mode == batch_mode:
        parser.error(
            "Provide exactly one pair: --request/--response or "
            "--batch-request/--batch-response."
        )
    request_path = Path(args.request if single_mode else args.batch_request)
    response_path = Path(args.response if single_mode else args.batch_response)
    with request_path.open("r", encoding="utf-8") as handle:
        return json.load(handle), response_path, batch_mode


def _safe_internal_name(index: int) -> str:
    return f"candidate_{index:04d}"


def _build_inputs(
    candidates: list[dict[str, Any]],
    input_dir: Path,
    target_sequence: str,
    target_template_pdb: str,
) -> dict[str, dict[str, Any]]:
    import yaml

    input_dir.mkdir(parents=True, exist_ok=True)
    mapping: dict[str, dict[str, Any]] = {}
    for index, candidate in enumerate(candidates, 1):
        internal_name = _safe_internal_name(index)
        input_path = input_dir / f"{internal_name}.yaml"
        payload = {
            "version": 1,
            "sequences": [
                {
                    "protein": {
                        "id": "A",
                        "sequence": target_sequence,
                        "msa": "empty",
                    }
                },
                {
                    "protein": {
                        "id": "B",
                        "sequence": candidate["sequence"],
                        "msa": "empty",
                    }
                },
            ],
            "templates": [
                {
                    "pdb": str(Path(target_template_pdb).resolve()),
                    "chain_id": "A",
                    "template_id": "A1",
                }
            ],
        }
        with input_path.open("w", encoding="utf-8") as handle:
            yaml.safe_dump(payload, handle, sort_keys=False)
        mapping[internal_name] = {
            "candidate": candidate,
            "input_path": str(input_path),
        }
    return mapping


def _run_boltz(
    input_dir: Path,
    output_dir: Path,
    parameters: dict[str, Any],
    seed: int,
    diffusion_samples: int,
) -> None:
    import boltz.main as boltz_main
    from click.testing import CliRunner

    boltz_main.download_boltz2 = _prepare_structure_only_cache
    arguments = [
        "predict",
        str(input_dir),
        "--out_dir",
        str(output_dir),
        "--model",
        str(parameters.get("model", "boltz2")),
        "--recycling_steps",
        str(int(parameters.get("recycling_steps", 3))),
        "--diffusion_samples",
        str(diffusion_samples),
        "--sampling_steps",
        str(int(parameters.get("sampling_steps", 200))),
        "--seed",
        str(seed),
        "--preprocessing-threads",
        str(int(parameters.get("preprocessing_threads", 8))),
    ]
    maximum_parallel = int(parameters.get("max_parallel_samples", 0))
    if maximum_parallel > 0:
        arguments.extend(["--max_parallel_samples", str(maximum_parallel)])
    if bool(parameters.get("write_full_pde", True)):
        arguments.append("--write_full_pde")
    if bool(parameters.get("no_kernels", False)):
        arguments.append("--no_kernels")
    result = CliRunner().invoke(
        boltz_main.cli,
        arguments,
        catch_exceptions=False,
    )
    if result.exit_code != 0:
        raise RuntimeError(
            f"Boltz seed {seed} exited with {result.exit_code}: "
            f"{result.output[-2400:]}"
        )
    if not any(output_dir.rglob("confidence*.json")):
        raise RuntimeError(
            f"Boltz seed {seed} returned success but produced no confidence "
            f"files. Preprocessing output: {result.output[-4000:]}"
        )


def _model_index(path: Path) -> int:
    match = re.search(r"_model_(\d+)", path.stem)
    if not match:
        raise ValueError(f"Cannot parse diffusion model index: {path}")
    return int(match.group(1))


def _confidence_scores(confidence: dict[str, Any]) -> dict[str, float]:
    known_fields = (
        "confidence_score",
        "complex_plddt",
        "complex_iplddt",
        "complex_pde",
        "complex_ipde",
        "iptm",
        "protein_iptm",
        "ptm",
    )
    scores = {
        key: float(confidence[key])
        for key in known_fields
        if isinstance(confidence.get(key), (int, float))
        and not isinstance(confidence.get(key), bool)
    }
    pair = confidence.get("pair_chains_iptm", {})
    if isinstance(pair, dict):
        target_row = pair.get("0", pair.get(0, {}))
        candidate_row = pair.get("1", pair.get(1, {}))
        if isinstance(target_row, dict):
            value = target_row.get("1", target_row.get(1))
            if isinstance(value, (int, float)):
                scores["target_to_candidate_iptm"] = float(value)
        if isinstance(candidate_row, dict):
            value = candidate_row.get("0", candidate_row.get(0))
            if isinstance(value, (int, float)):
                scores["candidate_to_target_iptm"] = float(value)
    return scores


def _collect_candidate_samples(
    internal_name: str,
    seed_output_dir: Path,
    seed: int,
    thresholds: dict[str, object],
    paths: dict[str, Any],
    parameters: dict[str, Any],
    stage: str,
) -> list[dict[str, Any]]:
    confidence_files = sorted(
        seed_output_dir.rglob(
            f"confidence_{internal_name}_model_*.json"
        ),
        key=_model_index,
    )
    structures = {
        _model_index(path): path
        for path in seed_output_dir.rglob(f"{internal_name}_model_*.cif")
    }
    samples: list[dict[str, Any]] = []
    for confidence_path in confidence_files:
        model_index = _model_index(confidence_path)
        structure_path = structures.get(model_index)
        if structure_path is None:
            samples.append(
                {
                    "success": False,
                    "seed": seed,
                    "sample_index": model_index,
                    "stage": stage,
                    "error": "predicted_structure_missing",
                    "confidence_json": str(confidence_path),
                }
            )
            continue
        try:
            with confidence_path.open("r", encoding="utf-8") as handle:
                confidence = json.load(handle)
            sample_scores = _confidence_scores(confidence)
            blocking_scores, blocking_evidence, blocking_flags = (
                evaluate_blocking_proxy(
                    prediction_cif=structure_path,
                    reference_pdb=paths["blocking_reference_pdb"],
                    interface_csv=paths["blocking_interface_csv"],
                    thresholds=thresholds,
                    binding_iptm=sample_scores.get("iptm"),
                    target_uniprot_start=int(
                        parameters.get("target_uniprot_start", 41)
                    ),
                )
            )
            sample_scores.update(blocking_scores)
            samples.append(
                {
                    "success": True,
                    "seed": seed,
                    "sample_index": model_index,
                    "stage": stage,
                    "scores": sample_scores,
                    "blocking_evidence": blocking_evidence,
                    "single_sample_flags": blocking_flags,
                    "confidence_json": str(confidence_path),
                    "structure_cif": str(structure_path),
                }
            )
        except Exception as exc:
            samples.append(
                {
                    "success": False,
                    "seed": seed,
                    "sample_index": model_index,
                    "stage": stage,
                    "error": f"{type(exc).__name__}: {exc}",
                    "confidence_json": str(confidence_path),
                    "structure_cif": str(structure_path),
                }
            )
    if not confidence_files:
        samples.append(
            {
                "success": False,
                "seed": seed,
                "sample_index": -1,
                "stage": stage,
                "error": "confidence_json_missing",
            }
        )
    return samples


def _file_sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _structure_cache_signature(
    parameters: dict[str, Any],
    thresholds: dict[str, object],
    paths: dict[str, Any],
    stage: str,
    diffusion_samples: int,
) -> str:
    signature_paths = {
        key: _file_sha256(paths[key])
        for key in (
            "target_fasta",
            "target_template_pdb",
            "blocking_reference_pdb",
            "blocking_interface_csv",
        )
    }
    payload = {
        "runner_sha256": _file_sha256(Path(__file__).resolve()),
        "parameters": parameters,
        "thresholds": thresholds,
        "input_file_sha256": signature_paths,
        "stage": stage,
        "diffusion_samples": diffusion_samples,
    }
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def _load_cached_samples(
    cache_path: Path,
    seed: int,
    diffusion_samples: int,
) -> list[dict[str, Any]] | None:
    if not cache_path.is_file():
        return None
    try:
        value = json.loads(cache_path.read_text(encoding="utf-8"))
        samples = value["samples"]
        if len(samples) != diffusion_samples:
            return None
        if any(
            sample.get("success") is not True
            or int(sample.get("seed", -1)) != seed
            or not Path(str(sample.get("confidence_json", ""))).is_file()
            or not Path(str(sample.get("structure_cif", ""))).is_file()
            for sample in samples
        ):
            return None
        for sample in samples:
            sample["cache_reused"] = True
        return samples
    except (KeyError, TypeError, ValueError, json.JSONDecodeError):
        return None


def _write_cached_samples(
    cache_path: Path,
    signature: str,
    sequence_sha256: str,
    samples: list[dict[str, Any]],
) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "signature": signature,
        "candidate_sequence_sha256": sequence_sha256,
        "samples": samples,
    }
    temporary = cache_path.with_suffix(".tmp")
    temporary.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    temporary.replace(cache_path)


def _predict_stage(
    mapping: dict[str, dict[str, Any]],
    input_dir: Path,
    output_root: Path,
    parameters: dict[str, Any],
    thresholds: dict[str, object],
    paths: dict[str, Any],
    seeds: list[int],
    diffusion_samples: int,
    stage: str,
) -> dict[str, list[dict[str, Any]]]:
    samples = {internal_name: [] for internal_name in mapping}
    cache_root = Path(
        paths.get(
            "structure_cache_root",
            output_root.parents[2] / "_persistent_boltz2_structure_cache",
        )
    )
    signature = _structure_cache_signature(
        parameters, thresholds, paths, stage, diffusion_samples
    )
    for seed in seeds:
        cached_by_name: dict[str, list[dict[str, Any]]] = {}
        missing_mapping: dict[str, dict[str, Any]] = {}
        for internal_name, item in mapping.items():
            sequence_digest = hashlib.sha256(
                item["candidate"]["sequence"].encode("utf-8")
            ).hexdigest()
            cache_path = (
                cache_root
                / signature
                / f"seed_{seed}"
                / f"{sequence_digest}.json"
            )
            cached = _load_cached_samples(
                cache_path, seed, diffusion_samples
            )
            if cached is None:
                missing_mapping[internal_name] = item
            else:
                cached_by_name[internal_name] = cached
                samples[internal_name].extend(cached)

        if not missing_mapping:
            continue
        seed_input_dir = output_root / f"_inputs_seed_{seed}"
        seed_input_dir.mkdir(parents=True, exist_ok=True)
        for internal_name, item in missing_mapping.items():
            shutil.copy2(
                item["input_path"],
                seed_input_dir / f"{internal_name}.yaml",
            )
        seed_output_dir = output_root / f"seed_{seed}"
        _run_boltz(
            input_dir=seed_input_dir,
            output_dir=seed_output_dir,
            parameters=parameters,
            seed=seed,
            diffusion_samples=diffusion_samples,
        )
        for internal_name, item in missing_mapping.items():
            collected = _collect_candidate_samples(
                internal_name=internal_name,
                seed_output_dir=seed_output_dir,
                seed=seed,
                thresholds=thresholds,
                paths=paths,
                parameters=parameters,
                stage=stage,
            )
            samples[internal_name].extend(collected)
            if (
                len(collected) == diffusion_samples
                and all(sample.get("success") is True for sample in collected)
            ):
                sequence_digest = hashlib.sha256(
                    item["candidate"]["sequence"].encode("utf-8")
                ).hexdigest()
                cache_path = (
                    cache_root
                    / signature
                    / f"seed_{seed}"
                    / f"{sequence_digest}.json"
                )
                _write_cached_samples(
                    cache_path=cache_path,
                    signature=signature,
                    sequence_sha256=sequence_digest,
                    samples=collected,
                )
    return samples


def _aggregate_for_sort(
    samples: list[dict[str, Any]],
    thresholds: dict[str, object],
) -> tuple[dict[str, float | int], dict[str, Any]]:
    scores, evidence, _ = aggregate_structure_samples(samples, thresholds)
    return scores, evidence


def _deep_review_order(
    mapping: dict[str, dict[str, Any]],
    stage_one_samples: dict[str, list[dict[str, Any]]],
    thresholds: dict[str, object],
) -> list[str]:
    state_priority = {
        "STABLE_INTENDED_INTERFACE_SUPPORT": 0,
        "PROVISIONAL_INTENDED_INTERFACE_SUPPORT": 1,
        "STABLE_OTHER_PVRIG_INTERFACE": 2,
        "UNSTABLE_INTERFACE": 3,
        "INSUFFICIENT_SUCCESSFUL_SAMPLES": 4,
    }

    def key(internal_name: str) -> tuple[Any, ...]:
        scores, evidence = _aggregate_for_sort(
            stage_one_samples[internal_name], thresholds
        )
        return (
            state_priority.get(str(evidence.get("state")), 9),
            -float(scores.get("intended_interface_support_fraction", -1.0)),
            -float(scores.get("dominant_pose_cluster_fraction", -1.0)),
            -float(scores.get("blocking_interface_coverage_median", -1.0)),
            -float(
                scores.get(
                    "pvrl2_steric_overlap_vhh_residue_fraction_median", -1.0
                )
            ),
            -float(scores.get("iptm_median", -1.0)),
            str(mapping[internal_name]["candidate"]["candidate_id"]),
        )

    return sorted(mapping, key=key)


def _copy_deep_inputs(
    selected_names: list[str],
    mapping: dict[str, dict[str, Any]],
    deep_input_dir: Path,
) -> dict[str, dict[str, Any]]:
    deep_input_dir.mkdir(parents=True, exist_ok=True)
    deep_mapping: dict[str, dict[str, Any]] = {}
    for internal_name in selected_names:
        source = Path(mapping[internal_name]["input_path"])
        destination = deep_input_dir / source.name
        shutil.copy2(source, destination)
        deep_mapping[internal_name] = {
            **mapping[internal_name],
            "input_path": str(destination),
        }
    return deep_mapping


def _sanitized_samples(samples: list[dict[str, Any]]) -> list[dict[str, Any]]:
    sanitized: list[dict[str, Any]] = []
    for sample in samples:
        cleaned = dict(sample)
        blocking = dict(cleaned.get("blocking_evidence", {}))
        blocking.pop("candidate_ca_coordinates_in_reference_target_frame", None)
        cleaned["blocking_evidence"] = blocking
        sanitized.append(cleaned)
    return sanitized


def _candidate_result(
    candidate: dict[str, Any],
    samples: list[dict[str, Any]],
    thresholds: dict[str, object],
    deep_reviewed: bool,
) -> dict[str, Any]:
    scores, ensemble_evidence, flags = aggregate_structure_samples(
        samples, thresholds
    )
    successful = [sample for sample in samples if sample.get("success") is True]
    if not successful:
        status = "ERROR"
        flags = [*flags, "structural_ensemble_all_samples_failed"]
    else:
        status = "PASS" if not flags else "WARNING"
    artifacts = sorted(
        {
            str(sample[key])
            for sample in samples
            for key in ("confidence_json", "structure_cif")
            if sample.get(key)
        }
    )
    return {
        "candidate_sequence_sha256": hashlib.sha256(
            candidate["sequence"].encode("utf-8")
        ).hexdigest(),
        "status": status,
        "scores": scores,
        "flags": flags,
        "evidence": {
            "ensemble": ensemble_evidence,
            "deep_reviewed": deep_reviewed,
            "sample_records": _sanitized_samples(samples),
            "score_interpretation": (
                "Reported iPTM/confidence values are medians and IQRs across "
                "samples. No single iPTM cutoff is used as a hard gate."
            ),
            "disclaimer": (
                "Boltz confidence, cross-sample stability and the structural "
                "competition proxy do not prove PVRIG binding or PVRIG-PVRL2 "
                "blockade. Stability can be consistently wrong."
            ),
        },
        "artifacts": artifacts,
        "message": (
            "Boltz-2 target-template ensemble confidence and structural "
            "competition evidence were computed."
        ),
    }


def _evaluate_candidates(
    request: dict[str, Any],
    candidates: list[dict[str, Any]],
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    model = request["model"]
    parameters = dict(model["parameters"])
    thresholds = dict(model["thresholds"])
    paths = dict(model["paths"])
    artifact_dir = Path(request["artifact_dir"])
    target_sequence = first_fasta_sequence(paths["target_fasta"])
    target_template = paths["target_template_pdb"]
    input_dir = artifact_dir / "inputs_stage1"
    mapping = _build_inputs(
        candidates=candidates,
        input_dir=input_dir,
        target_sequence=target_sequence,
        target_template_pdb=target_template,
    )
    mapping_path = artifact_dir / "candidate_mapping.json"
    mapping_path.write_text(
        json.dumps(mapping, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    seeds = [int(value) for value in parameters.get("ensemble_seeds", [1, 2, 3, 4, 5])]
    stage_one_samples = _predict_stage(
        mapping=mapping,
        input_dir=input_dir,
        output_root=artifact_dir / "boltz_stage1",
        parameters=parameters,
        thresholds=thresholds,
        paths=paths,
        seeds=seeds,
        diffusion_samples=int(parameters.get("diffusion_samples", 1)),
        stage="stage1_broad_screen",
    )

    deep_enabled = bool(parameters.get("deep_review_enabled", True))
    deep_count = min(
        len(mapping), int(parameters.get("deep_review_candidate_count", 80))
    )
    deep_names: list[str] = []
    deep_samples: dict[str, list[dict[str, Any]]] = {}
    if deep_enabled and deep_count > 0:
        deep_names = _deep_review_order(
            mapping, stage_one_samples, thresholds
        )[:deep_count]
        deep_mapping = _copy_deep_inputs(
            selected_names=deep_names,
            mapping=mapping,
            deep_input_dir=artifact_dir / "inputs_stage2",
        )
        deep_samples = _predict_stage(
            mapping=deep_mapping,
            input_dir=artifact_dir / "inputs_stage2",
            output_root=artifact_dir / "boltz_stage2",
            parameters=parameters,
            thresholds=thresholds,
            paths=paths,
            seeds=seeds,
            diffusion_samples=int(
                parameters.get("deep_review_diffusion_samples", 5)
            ),
            stage="stage2_deep_review",
        )

    results: dict[str, dict[str, Any]] = {}
    deep_name_set = set(deep_names)
    for internal_name, item in mapping.items():
        candidate = item["candidate"]
        combined = list(stage_one_samples[internal_name])
        combined.extend(deep_samples.get(internal_name, []))
        results[candidate["candidate_id"]] = _candidate_result(
            candidate=candidate,
            samples=combined,
            thresholds=thresholds,
            deep_reviewed=internal_name in deep_name_set,
        )

    batch_evidence = {
        "target_template_pdb": str(Path(target_template).resolve()),
        "target_template_sha256": hashlib.sha256(
            Path(target_template).read_bytes()
        ).hexdigest(),
        "target_template_scope": (
            "9E6Y experimental PVRIG chain A only; PVRL2 and VHH poses are not "
            "provided as templates."
        ),
        "msa_mode": "single_sequence_no_external_server",
        "msa_risk": (
            "Explicit empty MSA is supported by Boltz but upstream documentation "
            "warns that empty MSAs can reduce accuracy."
        ),
        "stage1": {
            "candidate_count": len(mapping),
            "seeds": seeds,
            "diffusion_samples_per_seed": int(
                parameters.get("diffusion_samples", 1)
            ),
        },
        "stage2": {
            "enabled": deep_enabled,
            "candidate_count": len(deep_names),
            "candidate_ids": [
                mapping[name]["candidate"]["candidate_id"]
                for name in deep_names
            ],
            "selection_method": (
                "deterministic lexicographic structure-evidence order; no "
                "weighted total score"
            ),
            "seeds": seeds,
            "diffusion_samples_per_seed": int(
                parameters.get("deep_review_diffusion_samples", 5)
            ),
        },
        "candidate_mapping_path": str(mapping_path),
        "dependency_scope": (
            "Uses the Boltz-2 structure/confidence checkpoint only; the "
            "small-molecule affinity checkpoint is not loaded."
        ),
    }
    return results, batch_evidence


def main() -> None:
    request, response_path, batch_mode = _parse_arguments()
    if batch_mode:
        candidates = request["candidates"]
        results, batch_evidence = _evaluate_candidates(request, candidates)
        write_response(
            response_path,
            {
                "results": results,
                "batch_evidence": batch_evidence,
            },
        )
        return

    candidate = request["candidate"]
    results, batch_evidence = _evaluate_candidates(request, [candidate])
    result = results[candidate["candidate_id"]]
    result["evidence"]["batch_evidence"] = batch_evidence
    write_response(response_path, result)


if __name__ == "__main__":
    main()
