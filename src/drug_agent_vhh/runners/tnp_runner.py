from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import load_request, write_response


def _atomic_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    temporary.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    os.replace(temporary, path)


def _safe_identifier(candidate_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", candidate_id)


def _parse_result(
    result: dict[str, object],
    result_path: Path,
    sequence_sha256: str,
    artifacts: list[str] | None = None,
) -> dict[str, object]:
    metric_map = {
        "Total CDR Length": "total_cdr_length",
        "CDR3 Length": "cdr3_length",
        "CDR3 Compactness": "cdr3_compactness",
        "PSH": "patch_surface_hydrophobicity",
        "PPC": "patch_positive_charge",
        "PNC": "patch_negative_charge",
    }
    scores = {
        output_key: float(result[input_key])
        for input_key, output_key in metric_map.items()
    }
    raw_flags = result.get("Flags")
    if not isinstance(raw_flags, dict):
        raise RuntimeError("TNP result is missing its Flags object.")
    flags_by_metric = {
        str(key): str(value).lower() for key, value in raw_flags.items()
    }
    red_metrics = sorted(
        key for key, value in flags_by_metric.items() if value == "red"
    )
    amber_metrics = sorted(
        key for key, value in flags_by_metric.items() if value == "amber"
    )
    unknown_flags = {
        key: value
        for key, value in flags_by_metric.items()
        if value not in {"red", "amber", "green"}
    }
    if unknown_flags:
        raise RuntimeError(f"TNP returned unknown flag colours: {unknown_flags}")
    scores.update(
        {
            "red_flag_count": len(red_metrics),
            "amber_flag_count": len(amber_metrics),
            "developability_risk_count": len(red_metrics) + len(amber_metrics),
        }
    )
    flags = [f"tnp_red:{key}" for key in red_metrics]
    flags.extend(f"tnp_amber:{key}" for key in amber_metrics)
    status = "PASS" if not flags else "WARNING"
    return {
        "candidate_sequence_sha256": sequence_sha256,
        "status": status,
        "scores": scores,
        "flags": flags,
        "evidence": {
            "flags_by_metric": flags_by_metric,
            "raw_result": str(result_path),
            "interpretation": (
                "TNP traffic-light flags are calibrated against 36 "
                "clinical-stage nanobodies. Red and amber flags are kept "
                "separate and are not treated as measured failure."
            ),
        },
        "artifacts": artifacts or [str(result_path)],
        "message": "Therapeutic Nanobody Profiler completed.",
    }


def _collect_results(result_paths: list[Path]) -> dict[str, tuple[dict[str, object], Path]]:
    collected: dict[str, tuple[dict[str, object], Path]] = {}
    for result_path in result_paths:
        with result_path.open("r", encoding="utf-8") as handle:
            payload = json.load(handle)
        if not isinstance(payload, dict):
            continue
        for candidate_id, value in payload.items():
            if isinstance(value, dict) and "Flags" in value:
                collected[str(candidate_id)] = (value, result_path)
    return collected


def run_batch(request_path: Path, response_path: Path) -> None:
    with request_path.open("r", encoding="utf-8") as handle:
        request = json.load(handle)
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("Batch request requires a non-empty candidates array")
    artifact_dir = Path(request["artifact_dir"])
    output_dir = artifact_dir / "tnp_output"
    fasta_path = artifact_dir / "candidates.fasta"
    parameters = request["model"].get("parameters", {})
    ncores = int(parameters.get("ncores", parameters.get("ncpu", 8)))
    safe_to_candidate: dict[str, dict[str, object]] = {}
    fasta_lines: list[str] = []
    for candidate in candidates:
        candidate_id = str(candidate["candidate_id"])
        safe_name = _safe_identifier(candidate_id)
        if not safe_name or safe_name in safe_to_candidate:
            raise ValueError(
                f"TNP-safe candidate identifier collision or empty ID: {candidate_id!r}"
            )
        sequence = str(candidate["sequence"]).upper()
        safe_to_candidate[safe_name] = {
            "candidate_id": candidate_id,
            "sequence": sequence,
        }
        fasta_lines.extend([f">{safe_name}", sequence])
    fasta_path.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
    executable = Path(sys.executable).parent / "TNP"
    command = [
        str(executable),
        "--name",
        "batch",
        "--output",
        str(output_dir),
        "--file",
        str(fasta_path),
        "--ncores",
        str(ncores),
    ]
    started = time.perf_counter()
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        cwd=artifact_dir,
    )
    runtime_seconds = time.perf_counter() - started
    if completed.returncode != 0:
        raise RuntimeError(
            f"TNP exited with {completed.returncode}: "
            f"{(completed.stderr or completed.stdout)[-2400:]}"
        )
    result_paths = sorted(output_dir.rglob("TNP_Results_*.json"))
    collected = _collect_results(result_paths)
    results: dict[str, object] = {}
    for safe_name, candidate in safe_to_candidate.items():
        candidate_id = str(candidate["candidate_id"])
        sequence = str(candidate["sequence"])
        if safe_name not in collected:
            results[candidate_id] = {
                "candidate_sequence_sha256": hashlib.sha256(
                    sequence.encode("utf-8")
                ).hexdigest(),
                "status": "ERROR",
                "scores": {},
                "flags": ["tnp_batch_result_missing"],
                "evidence": {"safe_candidate_id": safe_name},
                "message": "TNP batch output did not contain this candidate.",
            }
            continue
        result, result_path = collected[safe_name]
        candidate_files = [
            str(path)
            for path in sorted(output_dir.rglob("*"))
            if path.is_file() and safe_name in path.name
        ]
        results[candidate_id] = _parse_result(
            result,
            result_path,
            hashlib.sha256(sequence.encode("utf-8")).hexdigest(),
            candidate_files or [str(result_path)],
        )
    _atomic_json(
        response_path,
        {
            "results": results,
            "batch_evidence": {
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "candidate_count": len(candidates),
                "single_cli_invocation": True,
                "runtime_seconds": runtime_seconds,
                "ncores": ncores,
                "result_file_count": len(result_paths),
                "command": command,
                "python_version": platform.python_version(),
                "local_inference_only": True,
            },
        },
    )


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    artifact_dir = Path(request["artifact_dir"])
    output_dir = artifact_dir / "tnp_output"
    safe_name = _safe_identifier(str(candidate["candidate_id"]))
    executable = Path(sys.executable).parent / "TNP"
    command = [
        str(executable),
        "--name",
        safe_name,
        "--output",
        str(output_dir),
        "--seq",
        candidate["sequence"],
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        cwd=artifact_dir,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"TNP exited with {completed.returncode}: "
            f"{(completed.stderr or completed.stdout)[-1200:]}"
        )

    result_path = (
        output_dir / f"TNP_Results_SingleSeqEntry_{safe_name}.json"
    )
    if not result_path.is_file():
        matches = sorted(output_dir.rglob("TNP_Results_SingleSeqEntry_*.json"))
        if len(matches) != 1:
            raise RuntimeError(
                "TNP completed but its single-sequence JSON result was not "
                f"found (matches={len(matches)})."
            )
        result_path = matches[0]
    with result_path.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)
    if safe_name in payload:
        result = payload[safe_name]
    elif len(payload) == 1:
        result = next(iter(payload.values()))
    else:
        raise RuntimeError("TNP JSON does not contain the requested sequence.")

    artifacts = [
        str(path)
        for path in sorted(output_dir.rglob("*"))
        if path.is_file()
    ]
    write_response(
        response_path,
        _parse_result(
            result,
            result_path,
            hashlib.sha256(candidate["sequence"].upper().encode("utf-8")).hexdigest(),
            artifacts,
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
