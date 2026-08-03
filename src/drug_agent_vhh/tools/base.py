from __future__ import annotations

from abc import ABC, abstractmethod

from ..models import Candidate, TaskContext, ToolResult


class AgentTool(ABC):
    """Stable interface implemented by every model or rule-based tool."""

    name: str
    version: str
    stage: str
    decision_role: str = "active"

    def prepare(
        self,
        candidates: list[Candidate],
        context: TaskContext,
    ) -> None:
        """Optionally prepare one batch before per-candidate evaluation."""
        return None

    def healthcheck(self) -> dict[str, object]:
        """Return a read-only availability report for ``doctor``."""
        return {
            "name": self.name,
            "version": self.version,
            "stage": self.stage,
            "decision_role": self.decision_role,
            "state": "ready",
            "ready": True,
        }

    @abstractmethod
    def evaluate(
        self,
        candidate: Candidate,
        context: TaskContext,
    ) -> ToolResult:
        """Evaluate one candidate and return a traceable result."""
        raise NotImplementedError
