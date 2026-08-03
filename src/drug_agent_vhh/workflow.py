from __future__ import annotations

import platform
import time
import uuid
from datetime import UTC, datetime
from typing import Iterable

from .models import (
    Candidate,
    CandidateAssessment,
    TaskContext,
    ToolResult,
    ToolStatus,
    WorkflowRun,
)
from .tools.base import AgentTool


def aggregate_decision(
    results: Iterable[ToolResult],
    hard_gate_tools: set[str] | None = None,
) -> ToolStatus:
    active_results = [
        result for result in results if result.decision_role == "active"
    ]
    statuses = {result.status for result in active_results}
    if hard_gate_tools is None:
        hard_statuses = statuses
    else:
        hard_statuses = {
            result.status
            for result in active_results
            if result.tool_name in hard_gate_tools
        }
    if ToolStatus.FAIL in hard_statuses:
        return ToolStatus.FAIL
    if ToolStatus.ERROR in hard_statuses:
        return ToolStatus.ERROR
    if ToolStatus.FAIL in statuses or ToolStatus.ERROR in statuses:
        return ToolStatus.WARNING
    if ToolStatus.WARNING in statuses:
        return ToolStatus.WARNING
    if statuses == {ToolStatus.SKIPPED}:
        return ToolStatus.SKIPPED
    if statuses and statuses <= {ToolStatus.PASS, ToolStatus.SKIPPED}:
        return ToolStatus.PASS
    return ToolStatus.SKIPPED


class DeterministicWorkflow:
    """Run registered tools in a fixed, inspectable order."""

    def __init__(
        self,
        tools: list[AgentTool],
        context: TaskContext,
        pipeline_version: str,
        fail_fast: bool = False,
    ) -> None:
        tool_names = [tool.name for tool in tools]
        if len(tool_names) != len(set(tool_names)):
            raise ValueError("Registered tool names must be unique.")

        self.tools = tools
        self.context = context
        self.pipeline_version = pipeline_version
        self.fail_fast = fail_fast
        configured_hard_gates = context.config.get("workflow", {}).get(
            "hard_gate_tools"
        )
        self.hard_gate_tools = (
            {str(name) for name in configured_hard_gates}
            if isinstance(configured_hard_gates, list)
            else None
        )

    def run(
        self,
        candidates: list[Candidate],
        input_manifest: dict[str, object] | None = None,
    ) -> WorkflowRun:
        started = time.perf_counter()
        run_id = (
            datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
            + "-"
            + uuid.uuid4().hex[:8]
        )
        self.context.run_id = run_id
        assessments: list[CandidateAssessment] = []
        prepare_errors: dict[str, str] = {}

        for tool in self.tools:
            try:
                tool.prepare(candidates, self.context)
            except Exception as exc:
                prepare_errors[tool.name] = f"{type(exc).__name__}: {exc}"

        for candidate in candidates:
            results: list[ToolResult] = []
            for tool in self.tools:
                if tool.name in prepare_errors:
                    result = ToolResult(
                        tool_name=tool.name,
                        tool_version=tool.version,
                        stage=tool.stage,
                        status=ToolStatus.ERROR,
                        decision_role=tool.decision_role,
                        flags=["tool_prepare_exception"],
                        message=prepare_errors[tool.name],
                    )
                else:
                    try:
                        result = tool.evaluate(candidate, self.context)
                    except Exception as exc:  # no model may hide a run
                        result = ToolResult(
                            tool_name=tool.name,
                            tool_version=tool.version,
                            stage=tool.stage,
                            status=ToolStatus.ERROR,
                            decision_role=tool.decision_role,
                            flags=["tool_exception"],
                            message=f"{type(exc).__name__}: {exc}",
                        )
                results.append(result)
                if (
                    self.fail_fast
                    and result.decision_role == "active"
                    and result.status in {
                        ToolStatus.FAIL,
                        ToolStatus.ERROR,
                    }
                    and (
                        self.hard_gate_tools is None
                        or tool.name in self.hard_gate_tools
                    )
                ):
                    break
            assessments.append(
                CandidateAssessment(
                    candidate=candidate,
                    tool_results=results,
                    decision=aggregate_decision(
                        results, self.hard_gate_tools
                    ),
                )
            )

        manifest = {
            "pipeline_version": self.pipeline_version,
            "created_at_utc": datetime.now(UTC).isoformat(),
            "python_version": platform.python_version(),
            "registered_tools": [
                {
                    "name": tool.name,
                    "version": tool.version,
                    "stage": tool.stage,
                    "decision_role": tool.decision_role,
                }
                for tool in self.tools
            ],
            "candidate_count": len(candidates),
            "duration_seconds": round(time.perf_counter() - started, 6),
            "input": input_manifest or {},
            "prepare_errors": prepare_errors,
        }
        return WorkflowRun(
            run_id=run_id,
            context=self.context,
            assessments=assessments,
            manifest=manifest,
        )
