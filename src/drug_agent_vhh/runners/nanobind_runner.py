from __future__ import annotations

import csv
import hashlib
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import load_request, write_response


_BOUNDED_INTERVAL = re.compile(
    r"^\[\s*([0-9.eE+-]+)\s*,\s*([0-9.eE+-]+)\s*\]\s*M$"
)
_LEFT_CENSORED = re.compile(r"^<\s*([0-9.eE+-]+)\s*M$")
_RIGHT_CENSORED = re.compile(r"^>\s*([0-9.eE+-]+)\s*M$")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_interval(description: str) -> tuple[float | None, float | None]:
    value = description.strip()
    match = _BOUNDED_INTERVAL.fullmatch(value)
    if match:
        return float(match.group(1)), float(match.group(2))
    match = _LEFT_CENSORED.fullmatch(value)
    if match:
        return 0.0, float(match.group(1))
    match = _RIGHT_CENSORED.fullmatch(value)
    if match:
        return float(match.group(1)), None
    raise ValueError(f"Unrecognised NanoBind Kd interval: {description!r}")


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    model = request["model"]
    paths = model["paths"]
    artifact_dir = Path(request["artifact_dir"])
    target_fasta = Path(paths["target_fasta"]).resolve()
    entrypoint = Path(paths["entrypoint"]).resolve()
    repository = Path(paths.get("repository", entrypoint.parent)).resolve()
    checkpoint = Path(
        paths.get(
            "checkpoint",
            repository / "output/checkpoint/NanoBind_pair_100.model",
        )
    ).resolve()

    nanobody_fasta = artifact_dir / "candidate_vhh.fasta"
    nanobody_fasta.write_text(
        f">{candidate['candidate_id']}\n{candidate['sequence']}\n",
        encoding="utf-8",
    )
    output_path = artifact_dir / "nanobind_affinity.csv"
    command = [
        sys.executable,
        str(entrypoint),
        "--nb",
        str(nanobody_fasta),
        "--ag",
        str(target_fasta),
        "--output",
        str(output_path),
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        cwd=repository,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"NanoBind exited with {completed.returncode}: "
            f"{(completed.stderr or completed.stdout)[-1200:]}"
        )
    if not output_path.is_file():
        raise RuntimeError("NanoBind completed but did not create its CSV output.")

    with output_path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise RuntimeError(
            f"Expected one NanoBind output row, found {len(rows)}."
        )
    row = rows[0]
    descriptions = [
        item.strip()
        for item in row["predicted_Kd_intervals"].split(";")
        if item.strip()
    ]
    if not descriptions:
        raise RuntimeError("NanoBind returned an empty Kd interval.")

    parsed = [_parse_interval(item) for item in descriptions]
    finite_lowers = [value[0] for value in parsed if value[0] is not None]
    finite_uppers = [value[1] for value in parsed if value[1] is not None]
    lower = min(finite_lowers) if finite_lowers else None
    upper = (
        max(finite_uppers)
        if finite_uppers and all(value[1] is not None for value in parsed)
        else None
    )
    best_positions = [
        int(item)
        for item in row.get("best_positions", "").split(",")
        if item.strip()
    ]
    flags: list[str] = []
    if len(descriptions) > 1:
        flags.append("ambiguous_affinity_interval")
    if upper is None:
        flags.append("right_censored_affinity")

    write_response(
        response_path,
        {
            "status": "WARNING" if flags else "PASS",
            "scores": {
                "affinity_lower_molar": lower,
                "affinity_upper_molar": upper,
                "affinity_interval_count": len(descriptions),
                "best_position_min": min(best_positions)
                if best_positions
                else None,
                "best_position_max": max(best_positions)
                if best_positions
                else None,
            },
            "flags": flags,
            "evidence": {
                "predicted_kd_intervals": descriptions,
                "output_semantics": (
                    "NanoBind-affi predicts one or more Kd ranges; no point Kd "
                    "is inferred. The Pareto objective uses the conservative "
                    "finite upper bound only when available."
                ),
                "command": command,
                "repository": str(repository),
                "checkpoint": str(checkpoint),
                "checkpoint_sha256": _sha256(checkpoint),
                "raw_output": str(output_path),
            },
            "artifacts": [str(nanobody_fasta), str(output_path)],
            "message": "NanoBind-affi Kd interval prediction completed.",
        },
    )


if __name__ == "__main__":
    main()
