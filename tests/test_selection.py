from __future__ import annotations

import sys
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
from drug_agent_vhh.selection import (
    Objective,
    imgt_cdr_absolute_differences,
    non_dominated_ranks,
    select_candidates,
)
from drug_agent_vhh.tools.configured_model import ConfiguredModelTool


def assessment(
    candidate_id: str,
    sequence: str,
    expression: float | None,
    risk: float | None,
) -> CandidateAssessment:
    results = []
    if expression is not None:
        results.append(
            ToolResult(
                tool_name="rp3net",
                tool_version="test",
                stage="expression",
                status=ToolStatus.PASS,
                scores={"expression_probability": expression},
            )
        )
    if risk is not None:
        results.append(
            ToolResult(
                tool_name="risk_model",
                tool_version="test",
                stage="risk",
                status=ToolStatus.PASS,
                scores={"risk_count": risk},
            )
        )
    return CandidateAssessment(
        candidate=Candidate(candidate_id=candidate_id, sequence=sequence),
        tool_results=results,
        decision=ToolStatus.PASS,
    )


class SelectionTest(unittest.TestCase):
    def test_exact_pareto_ranks_do_not_use_weighted_total(self) -> None:
        first = assessment("first", "C" + "A" * 118 + "C", 0.9, 2)
        dominated = assessment("dominated", "C" + "D" * 118 + "C", 0.8, 3)
        tradeoff = assessment("tradeoff", "C" + "E" * 118 + "C", 0.7, 1)
        objectives = [
            Objective("rp3net", "expression_probability", "maximize"),
            Objective("risk_model", "risk_count", "minimize"),
        ]
        ranks = non_dominated_ranks(
            [first, dominated, tradeoff], objectives
        )
        self.assertEqual(ranks["first"], 1)
        self.assertEqual(ranks["tradeoff"], 1)
        self.assertEqual(ranks["dominated"], 2)

        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[first, dominated, tradeoff],
            manifest={},
        )
        config = {
            "selection": {
                "weighted_total_score_used": False,
                "minimum_sequence_distance": 0.0,
                "max_candidates": 3,
                "objectives": [
                    {
                        "tool": "rp3net",
                        "score": "expression_probability",
                        "direction": "maximize",
                    },
                    {
                        "tool": "risk_model",
                        "score": "risk_count",
                        "direction": "minimize",
                    },
                ],
            }
        }
        selected = select_candidates(run, config)
        self.assertFalse(selected["weighted_total_score_used"])
        self.assertEqual(
            {item["candidate_id"] for item in selected["selected"]},
            {"first", "dominated", "tradeoff"},
        )

    def test_partial_score_does_not_disable_dimension_for_everyone(self) -> None:
        complete = assessment("complete", "C" + "A" * 118 + "C", 0.9, 1)
        incomplete = assessment("incomplete", "C" + "D" * 118 + "C", 0.8, None)
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[complete, incomplete],
            manifest={},
        )
        config = {
            "selection": {
                "objectives": [
                    {
                        "tool": "rp3net",
                        "score": "expression_probability",
                        "direction": "maximize",
                    },
                    {
                        "tool": "risk_model",
                        "score": "risk_count",
                        "direction": "minimize",
                    },
                ]
            }
        }
        selected = select_candidates(run, config)
        self.assertEqual(
            [item["candidate_id"] for item in selected["selected"]],
            ["complete"],
        )
        self.assertEqual(
            selected["rejected"][0]["reason"],
            "missing_active_objective_scores",
        )

    def test_hierarchical_pareto_keeps_target_tier_ahead_of_risk(self) -> None:
        high_target = CandidateAssessment(
            candidate=Candidate("high-target", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.PASS,
                    scores={"binding": 0.9},
                ),
                ToolResult(
                    tool_name="risk_model",
                    tool_version="test",
                    stage="risk",
                    status=ToolStatus.PASS,
                    scores={"risk_count": 10},
                ),
            ],
            decision=ToolStatus.PASS,
        )
        low_target = CandidateAssessment(
            candidate=Candidate("low-target", "C" + "D" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.PASS,
                    scores={"binding": 0.8},
                ),
                ToolResult(
                    tool_name="risk_model",
                    tool_version="test",
                    stage="risk",
                    status=ToolStatus.PASS,
                    scores={"risk_count": 0},
                ),
            ],
            decision=ToolStatus.PASS,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[low_target, high_target],
            manifest={},
        )
        config = {
            "selection": {
                "minimum_sequence_distance": 0.0,
                "max_candidates": 2,
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "target_model",
                                "score": "binding",
                                "direction": "maximize",
                            }
                        ],
                    },
                    {
                        "name": "risk",
                        "objectives": [
                            {
                                "tool": "risk_model",
                                "score": "risk_count",
                                "direction": "minimize",
                            }
                        ],
                    },
                ],
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(
            [item["candidate_id"] for item in selected["selected"]],
            ["high-target", "low-target"],
        )
        self.assertEqual(
            selected["selected"][0]["priority_rank_vector"],
            [1, 1],
        )
        self.assertEqual(
            selected["selected"][0]["tier_ranks"],
            {"target": 1, "risk": 1},
        )

    def test_required_target_tier_stops_selection_without_scores(self) -> None:
        only_risk = assessment(
            "only-risk",
            "C" + "A" * 118 + "C",
            expression=None,
            risk=0,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[only_risk],
            manifest={},
        )
        config = {
            "selection": {
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "target_model",
                                "score": "binding",
                                "direction": "maximize",
                            }
                        ],
                    },
                    {
                        "name": "risk",
                        "objectives": [
                            {
                                "tool": "risk_model",
                                "score": "risk_count",
                                "direction": "minimize",
                            }
                        ],
                    },
                ]
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(selected["selected"], [])
        self.assertEqual(
            selected["unmet_required_tiers"][0]["tier"],
            "target",
        )

    def test_warning_flag_routes_candidate_to_review_only(self) -> None:
        candidate = CandidateAssessment(
            candidate=Candidate("review-me", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="boltz2",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.WARNING,
                    scores={"iptm": 0.4},
                    flags=["low_interface_iptm"],
                )
            ],
            decision=ToolStatus.WARNING,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[candidate],
            manifest={},
        )
        config = {
            "selection": {
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "boltz2",
                                "score": "iptm",
                                "direction": "maximize",
                            }
                        ],
                    }
                ],
                "review_only_flags": [
                    {
                        "tool": "boltz2",
                        "flags": ["low_interface_iptm"],
                    }
                ],
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(selected["selected"], [])
        self.assertEqual(selected["rejected"], [])
        self.assertEqual(
            selected["review_only"][0]["candidate_id"],
            "review-me",
        )
        self.assertEqual(
            selected["review_only"][0]["evidence"][0]["flags"],
            ["low_interface_iptm"],
        )

    def test_hard_failure_is_not_duplicated_in_review_only(self) -> None:
        candidate = CandidateAssessment(
            candidate=Candidate("hard-fail", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="boltz2",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.FAIL,
                    flags=["low_interface_iptm"],
                )
            ],
            decision=ToolStatus.FAIL,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[candidate],
            manifest={},
        )
        config = {
            "selection": {
                "review_only_flags": [
                    {
                        "tool": "boltz2",
                        "flags": ["low_interface_iptm"],
                    }
                ]
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(selected["selected"], [])
        self.assertEqual(selected["review_only"], [])
        self.assertEqual(
            selected["rejected"][0]["candidate_id"],
            "hard-fail",
        )

    def test_hard_failure_is_not_duplicated_in_review_only(self) -> None:
        candidate = CandidateAssessment(
            candidate=Candidate("reject-me", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="boltz2",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.WARNING,
                    scores={"iptm": 0.4},
                    flags=["low_interface_iptm"],
                )
            ],
            decision=ToolStatus.FAIL,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[candidate],
            manifest={},
        )
        config = {
            "selection": {
                "objectives": [
                    {
                        "tool": "boltz2",
                        "score": "iptm",
                        "direction": "maximize",
                    }
                ],
                "review_only_flags": [
                    {
                        "tool": "boltz2",
                        "flags": ["low_interface_iptm"],
                    }
                ],
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(selected["selected"], [])
        self.assertEqual(selected["review_only"], [])
        self.assertEqual(
            selected["rejected"][0]["candidate_id"],
            "reject-me",
        )

    def test_missing_optional_tier_scores_are_ranked_last(self) -> None:
        complete = CandidateAssessment(
            candidate=Candidate("complete-risk", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.PASS,
                    scores={"binding": 0.9},
                ),
                ToolResult(
                    tool_name="risk_model",
                    tool_version="test",
                    stage="risk",
                    status=ToolStatus.PASS,
                    scores={"risk_count": 1},
                ),
            ],
            decision=ToolStatus.PASS,
        )
        missing = CandidateAssessment(
            candidate=Candidate("missing-risk", "C" + "D" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.PASS,
                    scores={"binding": 0.9},
                ),
                ToolResult(
                    tool_name="risk_model",
                    tool_version="test",
                    stage="risk",
                    status=ToolStatus.ERROR,
                ),
            ],
            decision=ToolStatus.WARNING,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[complete, missing],
            manifest={},
        )
        config = {
            "selection": {
                "minimum_sequence_distance": 0.0,
                "max_candidates": 2,
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "target_model",
                                "score": "binding",
                                "direction": "maximize",
                            }
                        ],
                    },
                    {
                        "name": "risk",
                        "minimum_active_objectives": 0,
                        "objectives": [
                            {
                                "tool": "risk_model",
                                "score": "risk_count",
                                "direction": "minimize",
                            }
                        ],
                    },
                ],
            }
        }

        selected = select_candidates(run, config)
        selected_by_id = {
            item["candidate_id"]: item for item in selected["selected"]
        }

        self.assertEqual(set(selected_by_id), {"complete-risk", "missing-risk"})
        self.assertEqual(
            selected_by_id["complete-risk"]["priority_rank_vector"],
            [1, 1],
        )
        self.assertEqual(
            selected_by_id["missing-risk"]["priority_rank_vector"],
            [1, 2],
        )
        self.assertEqual(
            selected["missing_tier_scores_ranked_last"][0]["candidate_id"],
            "missing-risk",
        )

    def test_missing_required_candidate_scores_route_to_review(self) -> None:
        complete = CandidateAssessment(
            candidate=Candidate("complete-target", "C" + "A" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.PASS,
                    scores={"binding": 0.9},
                )
            ],
            decision=ToolStatus.PASS,
        )
        missing = CandidateAssessment(
            candidate=Candidate("missing-target", "C" + "D" * 118 + "C"),
            tool_results=[
                ToolResult(
                    tool_name="target_model",
                    tool_version="test",
                    stage="binding",
                    status=ToolStatus.ERROR,
                )
            ],
            decision=ToolStatus.WARNING,
        )
        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[complete, missing],
            manifest={},
        )
        config = {
            "selection": {
                "minimum_sequence_distance": 0.0,
                "max_candidates": 2,
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "target_model",
                                "score": "binding",
                                "direction": "maximize",
                            }
                        ],
                    }
                ],
            }
        }

        selected = select_candidates(run, config)

        self.assertEqual(
            [item["candidate_id"] for item in selected["selected"]],
            ["complete-target"],
        )
        self.assertEqual(
            selected["review_only"][0]["candidate_id"],
            "missing-target",
        )
        self.assertEqual(
            selected["review_only"][0]["reason"],
            "insufficient_required_tier_scores",
        )

    def test_imgt_cdr_absolute_difference_and_diversity_gate(self) -> None:
        def make_candidate(
            candidate_id: str,
            framework_residue: str,
            binding: float,
            cdr3_positions: list[str],
            cdr3_sequence: str,
        ) -> CandidateAssessment:
            return CandidateAssessment(
                candidate=Candidate(
                    candidate_id,
                    "C" + framework_residue * 118 + "C",
                ),
                tool_results=[
                    ToolResult(
                        tool_name="anarcii",
                        tool_version="test",
                        stage="numbering",
                        status=ToolStatus.PASS,
                        evidence={
                            "cdrs": {
                                "CDR1": {
                                    "positions": ["27", "28"],
                                    "sequence": "AC",
                                },
                                "CDR2": {
                                    "positions": ["56", "57"],
                                    "sequence": "GG",
                                },
                                "CDR3": {
                                    "positions": cdr3_positions,
                                    "sequence": cdr3_sequence,
                                },
                            }
                        },
                    ),
                    ToolResult(
                        tool_name="target_model",
                        tool_version="test",
                        stage="binding",
                        status=ToolStatus.PASS,
                        scores={"binding": binding},
                    ),
                ],
                decision=ToolStatus.PASS,
            )

        first = make_candidate(
            "first", "A", 0.9, ["105", "106"], "ST"
        )
        same_cdrs = make_candidate(
            "same-cdrs", "D", 0.8, ["105", "106"], "ST"
        )
        inserted = make_candidate(
            "inserted", "E", 0.7, ["105", "106", "106A"], "STS"
        )
        differences = imgt_cdr_absolute_differences(first, inserted)
        self.assertEqual(
            differences,
            {"CDR1": 0, "CDR2": 0, "CDR3": 1, "total": 1},
        )

        run = WorkflowRun(
            run_id="test",
            context=TaskContext("PVRIG", "PVRL2", "block", "VHH"),
            assessments=[same_cdrs, first],
            manifest={},
        )
        config = {
            "selection": {
                "minimum_cdr_residue_differences": 1,
                "max_candidates": 2,
                "objective_tiers": [
                    {
                        "name": "target",
                        "minimum_active_objectives": 1,
                        "objectives": [
                            {
                                "tool": "target_model",
                                "score": "binding",
                                "direction": "maximize",
                            }
                        ],
                    }
                ],
            }
        }
        selected = select_candidates(run, config)
        self.assertEqual(
            [item["candidate_id"] for item in selected["selected"]],
            ["first"],
        )
        self.assertEqual(
            selected["rejected"][0]["reason"],
            "imgt_cdr_too_similar_to_selected",
        )
        self.assertEqual(selected["pass_count"], 1)
        self.assertEqual(
            selected["full_ranking"][0]["boundary_marker"],
            "LAST_PASS",
        )
        self.assertEqual(
            selected["full_ranking"][1]["boundary_marker"],
            "FIRST_NON_PASS",
        )

    def test_healthcheck_rejects_incomplete_weight(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            weight = Path(temporary_directory) / "weight.ckpt"
            weight.write_bytes(b"partial")
            tool = ConfiguredModelTool(
                "rp3net",
                {
                    "enabled": True,
                    "integration_state": "ready",
                    "version": "test",
                    "python": sys.executable,
                    "required_paths": [],
                    "required_files": [
                        {"path": str(weight), "minimum_bytes": 100}
                    ],
                },
            )
            health = tool.healthcheck()
        self.assertFalse(health["ready"])
        self.assertIn("required_files_invalid", health["problems"])


if __name__ == "__main__":
    unittest.main()
