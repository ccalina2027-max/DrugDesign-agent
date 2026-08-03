from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from drug_agent_vhh.models import (
    Candidate,
    CandidateAssessment,
    TaskContext,
    ToolResult,
    ToolStatus,
    WorkflowRun,
)
from drug_agent_vhh.selection import select_candidates
from drug_agent_vhh.tools.base import AgentTool
from drug_agent_vhh.tracking import RunStore
from drug_agent_vhh.workflow import DeterministicWorkflow, aggregate_decision


class StaticTool(AgentTool):
    def __init__(
        self,
        name: str,
        status: ToolStatus,
        decision_role: str = "active",
    ) -> None:
        self.name = name
        self.version = "test"
        self.stage = "test"
        self.status = status
        self.decision_role = decision_role
        self.calls = 0

    def evaluate(self, candidate: Candidate, context: TaskContext) -> ToolResult:
        self.calls += 1
        return ToolResult(
            tool_name=self.name,
            tool_version=self.version,
            stage=self.stage,
            status=self.status,
            decision_role=self.decision_role,
            scores={"value": 1.0},
        )


class RaisingShadowTool(StaticTool):
    def evaluate(self, candidate: Candidate, context: TaskContext) -> ToolResult:
        raise RuntimeError("expected shadow failure")


class ShadowSemanticsTest(unittest.TestCase):
    def test_shadow_statuses_do_not_change_active_decision(self) -> None:
        active = ToolResult("active", "test", "test", ToolStatus.PASS)
        for status in (
            ToolStatus.PASS,
            ToolStatus.WARNING,
            ToolStatus.FAIL,
            ToolStatus.ERROR,
            ToolStatus.SKIPPED,
        ):
            shadow = ToolResult(
                "shadow",
                "test",
                "test",
                status,
                decision_role="shadow",
            )
            self.assertEqual(
                aggregate_decision([active, shadow]), ToolStatus.PASS
            )

    def test_shadow_failure_does_not_trigger_fail_fast(self) -> None:
        shadow = StaticTool("shadow", ToolStatus.FAIL, "shadow")
        active = StaticTool("active", ToolStatus.PASS)
        workflow = DeterministicWorkflow(
            tools=[shadow, active],
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            pipeline_version="test",
            fail_fast=True,
        )
        run = workflow.run([Candidate("candidate", "C" + "A" * 118 + "C")])
        self.assertEqual(active.calls, 1)
        self.assertEqual(run.assessments[0].decision, ToolStatus.PASS)

    def test_shadow_exception_is_recorded_as_shadow(self) -> None:
        shadow = RaisingShadowTool("shadow", ToolStatus.ERROR, "shadow")
        active = StaticTool("active", ToolStatus.PASS)
        workflow = DeterministicWorkflow(
            tools=[shadow, active],
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            pipeline_version="test",
            fail_fast=True,
        )
        run = workflow.run([Candidate("candidate", "C" + "A" * 118 + "C")])
        result = run.assessments[0].tool_results[0]
        self.assertEqual(result.status, ToolStatus.ERROR)
        self.assertEqual(result.decision_role, "shadow")
        self.assertEqual(run.assessments[0].decision, ToolStatus.PASS)

    def test_shadow_trace_is_persisted(self) -> None:
        workflow = DeterministicWorkflow(
            tools=[StaticTool("shadow", ToolStatus.ERROR, "shadow")],
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            pipeline_version="test",
        )
        run = workflow.run([Candidate("candidate", "C" + "A" * 118 + "C")])
        self.assertEqual(run.assessments[0].decision, ToolStatus.SKIPPED)
        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = RunStore(temporary_directory).save(run)
            payload = json.loads(
                (Path(run_dir) / "candidates" / "candidate.json").read_text(
                    encoding="utf-8"
                )
            )
        self.assertEqual(
            payload["tool_results"][0]["decision_role"], "shadow"
        )

    def test_shadow_result_cannot_be_a_pareto_objective(self) -> None:
        assessment = CandidateAssessment(
            candidate=Candidate("candidate", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    "shadow",
                    "test",
                    "test",
                    ToolStatus.PASS,
                    decision_role="shadow",
                    scores={"value": 1.0},
                )
            ],
            decision=ToolStatus.PASS,
        )
        run = WorkflowRun(
            "test",
            TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            [assessment],
            {},
        )
        config = {
            "selection": {
                "objectives": [
                    {"tool": "shadow", "score": "value", "direction": "maximize"}
                ]
            }
        }
        with self.assertRaisesRegex(ValueError, "Shadow results"):
            select_candidates(run, config)

    def test_formal_selection_is_identical_with_or_without_shadow(self) -> None:
        def make_assessment(candidate_id: str, value: float) -> CandidateAssessment:
            return CandidateAssessment(
                candidate=Candidate(
                    candidate_id, "C" + ("A" if value > 0.5 else "D") * 118 + "C"
                ),
                tool_results=[
                    ToolResult(
                        "active",
                        "test",
                        "test",
                        ToolStatus.PASS,
                        scores={"value": value},
                    )
                ],
                decision=ToolStatus.PASS,
            )

        assessments = [make_assessment("first", 0.9), make_assessment("second", 0.8)]
        context = TaskContext("PVRIG", "PVRL2", "block", "VHH")
        base_run = WorkflowRun("base", context, assessments, {})
        shadow_assessments = []
        for item in assessments:
            shadow_assessments.append(
                CandidateAssessment(
                    item.candidate,
                    item.tool_results
                    + [
                        ToolResult(
                            "shadow",
                            "test",
                            "test",
                            ToolStatus.ERROR,
                            decision_role="shadow",
                        )
                    ],
                    item.decision,
                )
            )
        shadow_run = WorkflowRun("shadow", context, shadow_assessments, {})
        config = {
            "selection": {
                "minimum_sequence_distance": 0.0,
                "max_candidates": 2,
                "objectives": [
                    {"tool": "active", "score": "value", "direction": "maximize"}
                ],
            }
        }
        self.assertEqual(
            select_candidates(base_run, config)["selected"],
            select_candidates(shadow_run, config)["selected"],
        )


if __name__ == "__main__":
    unittest.main()
