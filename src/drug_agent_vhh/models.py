from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any


class ToolStatus(str, Enum):
    PASS = "PASS"
    WARNING = "WARNING"
    FAIL = "FAIL"
    ERROR = "ERROR"
    SKIPPED = "SKIPPED"


@dataclass(slots=True)
class Candidate:
    candidate_id: str
    sequence: str
    description: str = ""
    metadata: dict[str, Any] = field(default_factory=dict)


@dataclass(slots=True)
class TaskContext:
    target: str
    ligand: str
    intended_mechanism: str
    molecular_format: str
    config: dict[str, Any] = field(default_factory=dict)
    run_id: str = ""


@dataclass(slots=True)
class ToolResult:
    tool_name: str
    tool_version: str
    stage: str
    status: ToolStatus
    decision_role: str = "active"
    scores: dict[str, float | int | None] = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)
    evidence: dict[str, Any] = field(default_factory=dict)
    artifacts: list[str] = field(default_factory=list)
    message: str = ""
    duration_seconds: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        value = asdict(self)
        value["status"] = self.status.value
        return value


@dataclass(slots=True)
class CandidateAssessment:
    candidate: Candidate
    tool_results: list[ToolResult]
    decision: ToolStatus

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate": asdict(self.candidate),
            "tool_results": [result.to_dict() for result in self.tool_results],
            "decision": self.decision.value,
        }


@dataclass(slots=True)
class WorkflowRun:
    run_id: str
    context: TaskContext
    assessments: list[CandidateAssessment]
    manifest: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "context": asdict(self.context),
            "assessments": [
                assessment.to_dict() for assessment in self.assessments
            ],
            "manifest": self.manifest,
        }
