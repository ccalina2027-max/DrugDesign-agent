from __future__ import annotations

import hashlib
import json
import os
import subprocess
import time
from pathlib import Path
from typing import Any

from ..models import Candidate, TaskContext, ToolResult, ToolStatus
from .base import AgentTool


MODEL_METADATA: dict[str, dict[str, str]] = {
    "anarcii": {
        "name": "anarcii",
        "stage": "vhh_numbering",
        "runner": "anarcii_runner.py",
    },
    "boltz2": {
        "name": "boltz2",
        "stage": "binding_confidence",
        "runner": "boltz2_runner.py",
    },
    "nanobind": {
        "name": "nanobind",
        "stage": "affinity_range",
        "runner": "nanobind_runner.py",
    },
    "rp3net": {
        "name": "rp3net",
        "stage": "expression_probability",
        "runner": "rp3net_runner.py",
    },
    "tnp": {
        "name": "therapeutic_nanobody_profiler",
        "stage": "developability",
        "runner": "tnp_runner.py",
    },
    "abnativ2": {
        "name": "abnativ2",
        "stage": "humanness",
        "runner": "abnativ2_runner.py",
    },
    "netmhciipan43": {
        "name": "netmhciipan43",
        "stage": "immunogenicity_risk",
        "runner": "netmhciipan43_runner.py",
    },
    "esmc_sequence_risk": {
        "name": "esmc_sequence_risk",
        "stage": "sequence_plausibility_and_ood",
        "runner": "esmc_sequence_risk_runner.py",
    },
}


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


class ConfiguredModelTool(AgentTool):
    """Adapter that isolates every biological model behind one JSON protocol."""

    def __init__(self, model_key: str, spec: dict[str, Any]) -> None:
        if model_key not in MODEL_METADATA:
            raise ValueError(f"Unknown model key: {model_key}")
        metadata = MODEL_METADATA[model_key]
        self.model_key = model_key
        self.name = metadata["name"]
        self.stage = metadata["stage"]
        self.version = str(spec.get("version", "unknown"))
        self.decision_role = str(spec.get("decision_role", "active"))
        if self.decision_role not in {"active", "shadow"}:
            raise ValueError(
                f"Invalid decision role for {model_key}: {self.decision_role}"
            )
        self.spec = spec
        self._health_cache: dict[str, object] | None = None
        self._batch_results: dict[str, dict[str, Any]] | None = None
        self._batch_request_path: Path | None = None
        self._batch_response_path: Path | None = None
        self._batch_evidence: dict[str, Any] = {}
        default_runner = (
            Path(__file__).resolve().parents[1]
            / "runners"
            / metadata["runner"]
        )
        self.runner_path = Path(spec.get("runner_path", default_runner))

    def healthcheck(self) -> dict[str, object]:
        if self._health_cache is not None:
            return dict(self._health_cache)
        enabled = bool(self.spec.get("enabled", False))
        declared_state = str(self.spec.get("integration_state", "unknown"))
        python_path = Path(str(self.spec.get("python", "")))
        missing_paths = [
            str(path)
            for path in self.spec.get("required_paths", [])
            if not Path(str(path)).exists()
        ]
        invalid_files: list[dict[str, object]] = []
        for requirement in self.spec.get("required_files", []):
            path = Path(str(requirement["path"]))
            if not path.is_file():
                invalid_files.append(
                    {"path": str(path), "reason": "missing"}
                )
                continue
            minimum_bytes = int(requirement.get("minimum_bytes", 0))
            actual_bytes = path.stat().st_size
            if actual_bytes < minimum_bytes:
                invalid_files.append(
                    {
                        "path": str(path),
                        "reason": "too_small",
                        "minimum_bytes": minimum_bytes,
                        "actual_bytes": actual_bytes,
                    }
                )
                continue
            expected_sha256 = requirement.get("sha256")
            if expected_sha256 and _file_sha256(path) != expected_sha256:
                invalid_files.append(
                    {"path": str(path), "reason": "sha256_mismatch"}
                )
        problems: list[str] = []
        if not enabled:
            problems.append("disabled_by_config")
        if declared_state != "ready":
            problems.append(f"integration_state:{declared_state}")
        if not python_path.is_file() or not os.access(python_path, os.X_OK):
            problems.append("python_executable_missing")
        if not self.runner_path.is_file():
            problems.append("runner_missing")
        if missing_paths:
            problems.append("required_paths_missing")
        if invalid_files:
            problems.append("required_files_invalid")
        ready = enabled and not problems
        result = {
            "key": self.model_key,
            "name": self.name,
            "version": self.version,
            "stage": self.stage,
            "decision_role": self.decision_role,
            "enabled": enabled,
            "declared_state": declared_state,
            "ready": ready,
            "problems": problems,
            "missing_paths": missing_paths,
            "invalid_files": invalid_files,
            "python": str(python_path),
            "runner": str(self.runner_path),
            "source": self.spec.get("source", {}),
            "license": self.spec.get("license", "unknown"),
        }
        self._health_cache = result
        return dict(result)

    def prepare(
        self,
        candidates: list[Candidate],
        context: TaskContext,
    ) -> None:
        if not bool(self.spec.get("batch_prepare", False)):
            return
        health = self.healthcheck()
        if not health["ready"]:
            return
        artifact_root = Path(
            context.config.get("workflow", {}).get(
                "model_artifact_root", "data/interim/model_outputs"
            )
        )
        batch_dir = (
            artifact_root
            / (context.run_id or "untracked")
            / self.model_key
            / "_batch"
        ).resolve()
        batch_dir.mkdir(parents=True, exist_ok=False)
        request_path = batch_dir / "batch_request.json"
        response_path = batch_dir / "batch_response.json"
        request = {
            "candidates": [
                {
                    "candidate_id": candidate.candidate_id,
                    "sequence": candidate.sequence,
                    "description": candidate.description,
                }
                for candidate in candidates
            ],
            "context": {
                "target": context.target,
                "ligand": context.ligand,
                "intended_mechanism": context.intended_mechanism,
                "molecular_format": context.molecular_format,
            },
            "model": {
                "key": self.model_key,
                "version": self.version,
                "parameters": self.spec.get("parameters", {}),
                "thresholds": self.spec.get("thresholds", {}),
                "paths": self.spec.get("paths", {}),
            },
            "artifact_dir": str(batch_dir),
        }
        _write_json(request_path, request)
        command = [
            str(self.spec["python"]),
            str(self.runner_path),
            "--batch-request",
            str(request_path),
            "--batch-response",
            str(response_path),
        ]
        environment = os.environ.copy()
        environment.update(
            {
                str(key): str(value)
                for key, value in self.spec.get("environment", {}).items()
            }
        )
        timeout = int(self.spec.get("timeout_seconds", 3600))
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=environment,
        )
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout)[-2400:].strip()
            raise RuntimeError(
                f"Batch runner exited with {completed.returncode}: {detail}"
            )
        if not response_path.is_file():
            raise RuntimeError("Batch runner did not write response JSON.")
        with response_path.open("r", encoding="utf-8") as handle:
            response = json.load(handle)
        results = response.get("results")
        if not isinstance(results, dict):
            raise RuntimeError("Batch response field 'results' must be an object.")
        self._batch_results = results
        self._batch_request_path = request_path
        self._batch_response_path = response_path
        self._batch_evidence = dict(response.get("batch_evidence", {}))

    def evaluate(
        self,
        candidate: Candidate,
        context: TaskContext,
    ) -> ToolResult:
        started = time.perf_counter()
        health = self.healthcheck()
        if not health["ready"]:
            return ToolResult(
                tool_name=self.name,
                tool_version=self.version,
                stage=self.stage,
                status=ToolStatus.SKIPPED,
                decision_role=self.decision_role,
                flags=[str(item) for item in health["problems"]],
                evidence={"healthcheck": health},
                message=(
                    "Model was not evaluated because configured prerequisites "
                    "are unavailable."
                ),
                duration_seconds=round(time.perf_counter() - started, 6),
            )

        if bool(self.spec.get("batch_prepare", False)):
            if self._batch_results is None:
                return self._error(
                    started,
                    "batch_not_prepared",
                    "Batch model was not prepared for this workflow run.",
                )
            response = self._batch_results.get(candidate.candidate_id)
            if not isinstance(response, dict):
                return self._error(
                    started,
                    "batch_candidate_result_missing",
                    f"No batch result for candidate {candidate.candidate_id}.",
                )
            expected_digest = hashlib.sha256(
                candidate.sequence.encode("utf-8")
            ).hexdigest()
            actual_digest = response.get("candidate_sequence_sha256")
            if actual_digest != expected_digest:
                return self._error(
                    started,
                    "batch_candidate_digest_mismatch",
                    "Batch result sequence SHA256 does not match the candidate.",
                )
            try:
                status = ToolStatus(str(response["status"]))
            except (KeyError, ValueError, TypeError) as exc:
                return self._error(
                    started, "invalid_batch_response", f"Invalid status: {exc}"
                )
            evidence = dict(response.get("evidence", {}))
            evidence.update(
                {
                    "batch_evidence": self._batch_evidence,
                    "parameters": self.spec.get("parameters", {}),
                    "thresholds": self.spec.get("thresholds", {}),
                    "runner_path": str(self.runner_path),
                    "runner_sha256": _file_sha256(self.runner_path),
                    "batch_request_path": str(self._batch_request_path),
                    "batch_response_path": str(self._batch_response_path),
                    "candidate_sequence_sha256": expected_digest,
                    "source": self.spec.get("source", {}),
                    "license": self.spec.get("license", "unknown"),
                }
            )
            return ToolResult(
                tool_name=self.name,
                tool_version=self.version,
                stage=self.stage,
                status=status,
                decision_role=self.decision_role,
                scores=response.get("scores", {}),
                flags=response.get("flags", []),
                evidence=evidence,
                artifacts=response.get(
                    "artifacts", [str(self._batch_response_path)]
                ),
                message=str(response.get("message", "")),
                duration_seconds=round(time.perf_counter() - started, 6),
            )

        artifact_root = Path(
            context.config.get("workflow", {}).get(
                "model_artifact_root", "data/interim/model_outputs"
            )
        )
        sequence_digest = hashlib.sha256(
            candidate.sequence.encode("utf-8")
        ).hexdigest()[:16]
        run_component = context.run_id or "untracked"
        artifact_dir = (
            artifact_root
            / run_component
            / self.model_key
            / f"{candidate.candidate_id}-{sequence_digest}"
        ).resolve()
        artifact_dir.mkdir(parents=True, exist_ok=False)
        request_path = artifact_dir / "request.json"
        response_path = artifact_dir / "response.json"
        request = {
            "candidate": {
                "candidate_id": candidate.candidate_id,
                "sequence": candidate.sequence,
                "description": candidate.description,
            },
            "context": {
                "target": context.target,
                "ligand": context.ligand,
                "intended_mechanism": context.intended_mechanism,
                "molecular_format": context.molecular_format,
            },
            "model": {
                "key": self.model_key,
                "version": self.version,
                "parameters": self.spec.get("parameters", {}),
                "thresholds": self.spec.get("thresholds", {}),
                "paths": self.spec.get("paths", {}),
            },
            "artifact_dir": str(artifact_dir),
        }
        _write_json(request_path, request)
        command = [
            str(self.spec["python"]),
            str(self.runner_path),
            "--request",
            str(request_path),
            "--response",
            str(response_path),
        ]
        timeout = int(self.spec.get("timeout_seconds", 3600))
        environment = os.environ.copy()
        environment.update(
            {
                str(key): str(value)
                for key, value in self.spec.get("environment", {}).items()
            }
        )
        try:
            completed = subprocess.run(
                command,
                check=False,
                capture_output=True,
                text=True,
                timeout=timeout,
                env=environment,
            )
        except subprocess.TimeoutExpired:
            return self._error(started, "model_timeout", f"Timeout after {timeout}s")
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout)[-1200:].strip()
            return self._error(
                started,
                "runner_nonzero_exit",
                f"Runner exited with {completed.returncode}: {detail}",
            )
        if not response_path.is_file():
            return self._error(
                started, "response_missing", "Runner did not write response JSON."
            )
        try:
            with response_path.open("r", encoding="utf-8") as handle:
                response = json.load(handle)
            status = ToolStatus(str(response["status"]))
        except (KeyError, ValueError, TypeError, json.JSONDecodeError) as exc:
            return self._error(
                started, "invalid_response", f"Invalid runner response: {exc}"
            )

        evidence = dict(response.get("evidence", {}))
        evidence.update(
            {
                "parameters": self.spec.get("parameters", {}),
                "thresholds": self.spec.get("thresholds", {}),
                "runner_path": str(self.runner_path),
                "runner_sha256": _file_sha256(self.runner_path),
                "request_path": str(request_path),
                "response_path": str(response_path),
                "candidate_sequence_sha256": hashlib.sha256(
                    candidate.sequence.encode("utf-8")
                ).hexdigest(),
                "source": self.spec.get("source", {}),
                "license": self.spec.get("license", "unknown"),
            }
        )
        return ToolResult(
            tool_name=self.name,
            tool_version=self.version,
            stage=self.stage,
            status=status,
            decision_role=self.decision_role,
            scores=response.get("scores", {}),
            flags=response.get("flags", []),
            evidence=evidence,
            artifacts=response.get("artifacts", [str(response_path)]),
            message=str(response.get("message", "")),
            duration_seconds=round(time.perf_counter() - started, 6),
        )

    def _error(self, started: float, flag: str, message: str) -> ToolResult:
        return ToolResult(
            tool_name=self.name,
            tool_version=self.version,
            stage=self.stage,
            status=ToolStatus.ERROR,
            decision_role=self.decision_role,
            flags=[flag],
            evidence={"parameters": self.spec.get("parameters", {})},
            message=message,
            duration_seconds=round(time.perf_counter() - started, 6),
        )
