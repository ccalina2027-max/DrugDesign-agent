from __future__ import annotations

import argparse
import csv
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


def _public_score_row(row: dict[str, str]) -> dict[str, str]:
    return {
        key: value
        for key, value in row.items()
        if key not in {"input_seq", "aligned_seq"}
    }


def _run_score(
    executable: Path,
    sequence: str,
    model_type: str,
    output_dir: Path,
    output_id: str,
    ncpu: int,
    working_dir: Path,
) -> tuple[float, Path, dict[str, str]]:
    command = [
        str(executable),
        "score",
        "-nat",
        model_type,
        "-i",
        sequence,
        "-odir",
        str(output_dir),
        "-oid",
        output_id,
        "-align",
        "-isVHH",
        "-mean",
        "-ncpu",
        str(ncpu),
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        cwd=working_dir,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"AbNatiV exited with {completed.returncode}: "
            f"{(completed.stderr or completed.stdout)[-1200:]}"
        )
    score_files = sorted(output_dir.rglob("*_abnativ_seq_scores.csv"))
    if len(score_files) != 1:
        raise FileNotFoundError(
            "Expected one AbNatiV sequence score CSV, found "
            f"{len(score_files)}."
        )
    score_file = score_files[0]
    with score_file.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise ValueError(
            f"Expected one AbNatiV score row, found {len(rows)}."
        )
    row = rows[0]
    score_column = f"AbNatiV {model_type} Score"
    if score_column not in row:
        raise ValueError(
            f"AbNatiV output is missing exact column {score_column!r}; "
            f"available columns: {list(row)}"
        )
    return float(row[score_column]), score_file, row


def _run_score_batch(
    executable: Path,
    fasta_path: Path,
    model_type: str,
    output_dir: Path,
    output_id: str,
    ncpu: int,
    working_dir: Path,
) -> tuple[dict[str, tuple[float, dict[str, str]]], Path, list[str]]:
    command = [
        str(executable),
        "score",
        "-nat",
        model_type,
        "-i",
        str(fasta_path),
        "-odir",
        str(output_dir),
        "-oid",
        output_id,
        "-align",
        "-isVHH",
        "-mean",
        "-ncpu",
        str(ncpu),
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        cwd=working_dir,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"AbNatiV {model_type} exited with {completed.returncode}: "
            f"{(completed.stderr or completed.stdout)[-2400:]}"
        )
    score_files = sorted(output_dir.rglob("*_abnativ_seq_scores.csv"))
    if len(score_files) != 1:
        raise FileNotFoundError(
            f"Expected one AbNatiV {model_type} score CSV, found "
            f"{len(score_files)}."
        )
    score_file = score_files[0]
    score_column = f"AbNatiV {model_type} Score"
    rows_by_id: dict[str, tuple[float, dict[str, str]]] = {}
    with score_file.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            if score_column not in row:
                raise ValueError(
                    f"AbNatiV output is missing exact column {score_column!r}; "
                    f"available columns: {list(row)}"
                )
            sequence_id = str(row.get("seq_id", ""))
            if not sequence_id or sequence_id in rows_by_id:
                raise ValueError(
                    f"Missing or duplicate AbNatiV sequence identifier: {sequence_id!r}"
                )
            rows_by_id[sequence_id] = (float(row[score_column]), row)
    return rows_by_id, score_file, command


def _candidate_response(
    sequence_sha256: str,
    vh2: float,
    vhh2: float,
    warning_threshold: float,
    vh_file: Path,
    vhh_file: Path,
    vh_row: dict[str, str],
    vhh_row: dict[str, str],
) -> dict[str, object]:
    status = "PASS" if vh2 >= warning_threshold else "WARNING"
    flags = [] if status == "PASS" else ["low_vh2_nativeness"]
    return {
        "candidate_sequence_sha256": sequence_sha256,
        "status": status,
        "scores": {
            "vh2_nativeness": vh2,
            "vhh2_nativeness": vhh2,
        },
        "flags": flags,
        "evidence": {
            "vh2_score_column": "AbNatiV VH2 Score",
            "vhh2_score_column": "AbNatiV VHH2 Score",
            "vh2_raw_row": _public_score_row(vh_row),
            "vhh2_raw_row": _public_score_row(vhh_row),
            "interpretation": (
                "VH2 nativeness is used as a humanness proxy while VHH2 "
                "monitors preservation of camelid VHH nativeness. Overall "
                "scores are read explicitly, not substituted by FR/CDR "
                "subscores."
            ),
            "license_scope": "CC BY-NC-SA 4.0; non-commercial use only",
        },
        "artifacts": [str(vh_file), str(vhh_file)],
        "message": "AbNatiV2 VH2 and VHH2 nativeness were computed.",
    }


def run_batch(request_path: Path, response_path: Path) -> None:
    with request_path.open("r", encoding="utf-8") as handle:
        request = json.load(handle)
    candidates = request.get("candidates")
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("Batch request requires a non-empty candidates array")
    parameters = request["model"].get("parameters", {})
    thresholds = request["model"].get("thresholds", {})
    artifact_dir = Path(request["artifact_dir"])
    fasta_path = artifact_dir / "candidates.fasta"
    safe_to_candidate: dict[str, dict[str, str]] = {}
    fasta_lines: list[str] = []
    for candidate in candidates:
        candidate_id = str(candidate["candidate_id"])
        safe_id = _safe_identifier(candidate_id)
        if not safe_id or safe_id in safe_to_candidate:
            raise ValueError(
                f"AbNatiV-safe candidate identifier collision or empty ID: {candidate_id!r}"
            )
        sequence = str(candidate["sequence"]).upper()
        safe_to_candidate[safe_id] = {
            "candidate_id": candidate_id,
            "sequence": sequence,
        }
        fasta_lines.extend([f">{safe_id}", sequence])
    fasta_path.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")
    executable = Path(sys.executable).parent / "abnativ"
    ncpu = int(parameters.get("ncpu", 4))
    started = time.perf_counter()
    vh_rows, vh_file, vh_command = _run_score_batch(
        executable,
        fasta_path,
        "VH2",
        artifact_dir / "vh2",
        "vh2_batch",
        ncpu,
        artifact_dir,
    )
    vhh_rows, vhh_file, vhh_command = _run_score_batch(
        executable,
        fasta_path,
        "VHH2",
        artifact_dir / "vhh2",
        "vhh2_batch",
        ncpu,
        artifact_dir,
    )
    runtime_seconds = time.perf_counter() - started
    warning_threshold = float(thresholds.get("vh2_nativeness_warning", 0.8))
    results: dict[str, object] = {}
    for safe_id, candidate in safe_to_candidate.items():
        candidate_id = candidate["candidate_id"]
        sequence = candidate["sequence"]
        if safe_id not in vh_rows or safe_id not in vhh_rows:
            results[candidate_id] = {
                "candidate_sequence_sha256": hashlib.sha256(
                    sequence.encode("utf-8")
                ).hexdigest(),
                "status": "ERROR",
                "scores": {},
                "flags": ["abnativ2_batch_result_missing"],
                "evidence": {"safe_candidate_id": safe_id},
                "message": "AbNatiV batch output did not contain this candidate.",
            }
            continue
        vh2, vh_row = vh_rows[safe_id]
        vhh2, vhh_row = vhh_rows[safe_id]
        results[candidate_id] = _candidate_response(
            hashlib.sha256(sequence.encode("utf-8")).hexdigest(),
            vh2,
            vhh2,
            warning_threshold,
            vh_file,
            vhh_file,
            vh_row,
            vhh_row,
        )
    _atomic_json(
        response_path,
        {
            "results": results,
            "batch_evidence": {
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "candidate_count": len(candidates),
                "single_invocation_per_model_type": True,
                "runtime_seconds": runtime_seconds,
                "ncpu": ncpu,
                "commands": [vh_command, vhh_command],
                "python_version": platform.python_version(),
                "local_inference_only": True,
            },
        },
    )


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    parameters = request["model"]["parameters"]
    thresholds = request["model"]["thresholds"]
    artifact_dir = Path(request["artifact_dir"])
    executable = Path(sys.executable).parent / "abnativ"
    ncpu = int(parameters.get("ncpu", 4))
    vh2, vh_file, vh_row = _run_score(
        executable,
        candidate["sequence"],
        "VH2",
        artifact_dir / "vh2",
        "vh2",
        ncpu,
        artifact_dir,
    )
    vhh2, vhh_file, vhh_row = _run_score(
        executable,
        candidate["sequence"],
        "VHH2",
        artifact_dir / "vhh2",
        "vhh2",
        ncpu,
        artifact_dir,
    )
    warning_threshold = float(
        thresholds.get("vh2_nativeness_warning", 0.8)
    )
    write_response(
        response_path,
        _candidate_response(
            hashlib.sha256(candidate["sequence"].upper().encode("utf-8")).hexdigest(),
            vh2,
            vhh2,
            warning_threshold,
            vh_file,
            vhh_file,
            vh_row,
            vhh_row,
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
