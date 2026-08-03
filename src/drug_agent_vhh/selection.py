from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .models import CandidateAssessment, ToolStatus, WorkflowRun


@dataclass(frozen=True, slots=True)
class Objective:
    tool: str
    score: str
    direction: str

    @property
    def reference(self) -> str:
        return f"{self.tool}.{self.score}"


@dataclass(frozen=True, slots=True)
class ObjectiveTier:
    name: str
    objectives: list[Objective]
    minimum_active_objectives: int = 0


def _parse_objectives(specifications: list[dict[str, Any]]) -> list[Objective]:
    return [
        Objective(
            tool=str(item["tool"]),
            score=str(item["score"]),
            direction=str(item["direction"]),
        )
        for item in specifications
    ]


def _objective_tiers(selection: dict[str, Any]) -> list[ObjectiveTier]:
    specifications = selection.get("objective_tiers")
    if specifications is None:
        objectives = _parse_objectives(selection.get("objectives", []))
        return [ObjectiveTier("pareto", objectives)] if objectives else []
    tiers: list[ObjectiveTier] = []
    for index, item in enumerate(specifications):
        name = str(item.get("name", f"tier_{index + 1}"))
        objectives = _parse_objectives(item.get("objectives", []))
        minimum = int(item.get("minimum_active_objectives", 0))
        tiers.append(ObjectiveTier(name, objectives, minimum))
    return tiers


def _score(
    assessment: CandidateAssessment, objective: Objective
) -> float | None:
    for result in assessment.tool_results:
        if result.tool_name != objective.tool:
            continue
        if result.decision_role != "active":
            continue
        value = result.scores.get(objective.score)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return float(value)
    return None


def _dominates(
    left: CandidateAssessment,
    right: CandidateAssessment,
    objectives: list[Objective],
) -> bool:
    no_worse = True
    strictly_better = False
    for objective in objectives:
        left_value = _score(left, objective)
        right_value = _score(right, objective)
        if left_value is None or right_value is None:
            raise ValueError("Dominance comparison requires complete objectives.")
        if objective.direction == "maximize":
            no_worse &= left_value >= right_value
            strictly_better |= left_value > right_value
        else:
            no_worse &= left_value <= right_value
            strictly_better |= left_value < right_value
    return no_worse and strictly_better


def non_dominated_ranks(
    assessments: list[CandidateAssessment],
    objectives: list[Objective],
) -> dict[str, int]:
    """Assign exact Pareto ranks; no weighted sum is calculated."""
    remaining = list(assessments)
    ranks: dict[str, int] = {}
    rank = 1
    while remaining:
        front = [
            candidate
            for candidate in remaining
            if not any(
                _dominates(other, candidate, objectives)
                for other in remaining
                if other is not candidate
            )
        ]
        if not front:
            raise RuntimeError("Pareto ranking did not produce a front.")
        for candidate in front:
            ranks[candidate.candidate.candidate_id] = rank
        front_ids = {id(candidate) for candidate in front}
        remaining = [
            candidate
            for candidate in remaining
            if id(candidate) not in front_ids
        ]
        rank += 1
    return ranks


def normalized_edit_distance(left: str, right: str) -> float:
    """Return Levenshtein distance divided by the longer sequence length."""
    if left == right:
        return 0.0
    if not left or not right:
        return 1.0
    if len(left) > len(right):
        left, right = right, left
    previous = list(range(len(left) + 1))
    for right_index, right_residue in enumerate(right, 1):
        current = [right_index]
        for left_index, left_residue in enumerate(left, 1):
            current.append(
                min(
                    current[-1] + 1,
                    previous[left_index] + 1,
                    previous[left_index - 1] + (left_residue != right_residue),
                )
            )
        previous = current
    return previous[-1] / max(len(left), len(right))


def _imgt_cdr_maps(
    assessment: CandidateAssessment,
) -> dict[str, dict[str, str]] | None:
    for result in assessment.tool_results:
        if result.tool_name != "anarcii":
            continue
        cdrs = result.evidence.get("cdrs", {})
        output: dict[str, dict[str, str]] = {}
        for name in ("CDR1", "CDR2", "CDR3"):
            item = cdrs.get(name, {})
            positions = item.get("positions", [])
            sequence = item.get("sequence", "")
            if not isinstance(positions, list) or not isinstance(sequence, str):
                return None
            if len(positions) != len(sequence):
                return None
            output[name] = {
                str(position): residue
                for position, residue in zip(positions, sequence, strict=True)
            }
        return output
    return None


def imgt_cdr_absolute_differences(
    left: CandidateAssessment,
    right: CandidateAssessment,
) -> dict[str, int] | None:
    """Count IMGT-aligned substitutions, insertions and deletions as one each."""
    left_maps = _imgt_cdr_maps(left)
    right_maps = _imgt_cdr_maps(right)
    if left_maps is None or right_maps is None:
        return None
    differences: dict[str, int] = {}
    for name in ("CDR1", "CDR2", "CDR3"):
        positions = set(left_maps[name]) | set(right_maps[name])
        differences[name] = sum(
            left_maps[name].get(position) != right_maps[name].get(position)
            for position in positions
        )
    differences["total"] = sum(differences.values())
    return differences


def _continuous_tie_key(
    assessment: CandidateAssessment,
    objectives: list[Objective],
) -> tuple[Any, ...]:
    values: list[Any] = []
    for objective in objectives:
        value = _score(assessment, objective)
        if value is None:
            values.append(float("inf"))
        elif objective.direction == "maximize":
            values.append(-value)
        else:
            values.append(value)
    values.append(assessment.candidate.candidate_id)
    return tuple(values)


def _diverse_from_front(
    front: list[CandidateAssessment],
    selected: list[CandidateAssessment],
    remaining_slots: int,
    minimum_distance: float,
    minimum_cdr_differences: int | None = None,
) -> tuple[list[CandidateAssessment], list[dict[str, Any]]]:
    chosen: list[CandidateAssessment] = []
    rejected: list[dict[str, Any]] = []
    pool = list(front)
    while pool and len(chosen) < remaining_slots:
        reference = selected + chosen
        if not reference:
            best = pool[0]
            best_measure: float | int = (
                minimum_cdr_differences if minimum_cdr_differences is not None
                else 1.0
            )
            nearest: CandidateAssessment | None = None
            nearest_differences: dict[str, int] | None = None
        elif minimum_cdr_differences is not None:
            pairwise: dict[
                str, tuple[CandidateAssessment, dict[str, int]] | None
            ] = {}
            for item in pool:
                available = [
                    (other, imgt_cdr_absolute_differences(item, other))
                    for other in reference
                ]
                complete = [
                    (other, differences)
                    for other, differences in available
                    if differences is not None
                ]
                pairwise[item.candidate.candidate_id] = (
                    min(
                        complete,
                        key=lambda pair: (
                            pair[1]["total"],
                            pair[1]["CDR3"],
                            pair[1]["CDR1"],
                            pair[1]["CDR2"],
                            pair[0].candidate.candidate_id,
                        ),
                    )
                    if complete
                    else None
                )
            best = max(
                pool,
                key=lambda item: (
                    (
                        pairwise[item.candidate.candidate_id][1]["total"]
                        if pairwise[item.candidate.candidate_id] is not None
                        else -1
                    ),
                    (
                        pairwise[item.candidate.candidate_id][1]["CDR3"]
                        if pairwise[item.candidate.candidate_id] is not None
                        else -1
                    ),
                    item.candidate.candidate_id,
                ),
            )
            nearest_pair = pairwise[best.candidate.candidate_id]
            if nearest_pair is None:
                pool.remove(best)
                rejected.append(
                    {
                        "candidate_id": best.candidate.candidate_id,
                        "reason": "imgt_cdr_alignment_missing",
                    }
                )
                continue
            nearest, nearest_differences = nearest_pair
            best_measure = nearest_differences["total"]
        else:
            distances = {
                item.candidate.candidate_id: min(
                    normalized_edit_distance(
                        item.candidate.sequence, other.candidate.sequence
                    )
                    for other in reference
                )
                for item in pool
            }
            best = max(
                pool,
                key=lambda item: (
                    distances[item.candidate.candidate_id],
                    item.candidate.candidate_id,
                ),
            )
            best_measure = distances[best.candidate.candidate_id]
            nearest = min(
                reference,
                key=lambda other: (
                    normalized_edit_distance(
                        best.candidate.sequence, other.candidate.sequence
                    ),
                    other.candidate.candidate_id,
                ),
            )
            nearest_differences = None
        pool.remove(best)
        threshold = (
            minimum_cdr_differences
            if minimum_cdr_differences is not None
            else minimum_distance
        )
        if best_measure >= threshold:
            chosen.append(best)
        elif minimum_cdr_differences is not None:
            rejected.append(
                {
                    "candidate_id": best.candidate.candidate_id,
                    "reason": "imgt_cdr_too_similar_to_selected",
                    "nearest_selected_candidate_id": (
                        nearest.candidate.candidate_id if nearest else None
                    ),
                    "minimum_imgt_cdr_residue_differences": best_measure,
                    "imgt_cdr_differences": nearest_differences,
                }
            )
        else:
            rejected.append(
                {
                    "candidate_id": best.candidate.candidate_id,
                    "reason": "sequence_too_similar",
                    "nearest_selected_candidate_id": (
                        nearest.candidate.candidate_id if nearest else None
                    ),
                    "minimum_distance_to_selected": round(
                        float(best_measure), 6
                    ),
                }
            )
    for item in pool:
        rejected.append(
            {
                "candidate_id": item.candidate.candidate_id,
                "reason": "selection_capacity_reached",
            }
        )
    return chosen, rejected


def _full_ranking(
    run: WorkflowRun,
    active: list[Objective],
    active_tiers: list[ObjectiveTier],
    rank_vectors: dict[str, list[int]],
    selected_assessments: list[CandidateAssessment],
    review_only: list[dict[str, Any]],
    rejected: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], int]:
    assessment_by_id = {
        item.candidate.candidate_id: item for item in run.assessments
    }
    selected_order = {
        item.candidate.candidate_id: index
        for index, item in enumerate(selected_assessments, 1)
    }
    review_map: dict[str, list[dict[str, Any]]] = {}
    for item in review_only:
        review_map.setdefault(item["candidate_id"], []).append(item)
    rejected_map: dict[str, list[dict[str, Any]]] = {}
    for item in rejected:
        rejected_map.setdefault(item["candidate_id"], []).append(item)

    rows: list[dict[str, Any]] = []
    for candidate_id, assessment in assessment_by_id.items():
        if candidate_id in selected_order:
            group = 0
            final_status = "PASS"
            route = "selected"
            reasons: list[dict[str, Any]] = []
        elif candidate_id in review_map:
            group = 2
            final_status = "REVIEW"
            route = "review_only"
            reasons = review_map[candidate_id]
        elif assessment.decision == ToolStatus.ERROR:
            group = 3
            final_status = "ERROR"
            route = "hard_workflow_error"
            reasons = rejected_map.get(candidate_id, [])
        elif assessment.decision == ToolStatus.FAIL:
            group = 3
            final_status = "NOT_PASS"
            route = "hard_workflow_fail"
            reasons = rejected_map.get(candidate_id, [])
        else:
            group = 1
            final_status = "NOT_PASS"
            reasons = rejected_map.get(candidate_id, [])
            route = (
                "cdr_diversity_not_selected"
                if any(
                    item.get("reason")
                    == "imgt_cdr_too_similar_to_selected"
                    for item in reasons
                )
                else "capacity_or_evidence_not_selected"
            )

        cdr_sequences: dict[str, Any] = {}
        for name in ("CDR1", "CDR2", "CDR3"):
            cdr_sequences[name] = next(
                (
                    result.evidence.get("cdrs", {})
                    .get(name, {})
                    .get("sequence")
                    for result in assessment.tool_results
                    if result.tool_name == "anarcii"
                ),
                None,
            )
        vector = rank_vectors.get(candidate_id, [])
        nearest_reason = next(
            (
                item
                for item in reasons
                if item.get("nearest_selected_candidate_id")
            ),
            {},
        )
        rows.append(
            {
                "candidate_id": candidate_id,
                "sequence": assessment.candidate.sequence,
                "final_status": final_status,
                "route": route,
                "boundary_marker": "",
                "priority_rank_vector": vector,
                "tier_ranks": {
                    tier.name: rank
                    for tier, rank in zip(active_tiers, vector)
                },
                "selection_order": selected_order.get(candidate_id),
                "scores": {
                    objective.reference: _score(assessment, objective)
                    for objective in active
                },
                "CDR1": cdr_sequences["CDR1"],
                "CDR2": cdr_sequences["CDR2"],
                "CDR3": cdr_sequences["CDR3"],
                "imgt_cdr_alignment_available": (
                    _imgt_cdr_maps(assessment) is not None
                ),
                "nearest_selected_candidate_id": nearest_reason.get(
                    "nearest_selected_candidate_id"
                ),
                "imgt_cdr_differences_to_nearest_selected": nearest_reason.get(
                    "imgt_cdr_differences"
                ),
                "reasons": reasons,
                "_group": group,
                "_tie": _continuous_tie_key(assessment, active),
            }
        )
    rows.sort(
        key=lambda row: (
            row["_group"],
            (
                row["selection_order"]
                if row["selection_order"] is not None
                else float("inf")
            ),
            (
                tuple(row["priority_rank_vector"])
                if row["priority_rank_vector"]
                else (999999,)
            ),
            row["_tie"],
        )
    )
    for global_rank, row in enumerate(rows, 1):
        row["global_rank"] = global_rank
        row.pop("_group")
        row.pop("_tie")
    pass_count = sum(row["final_status"] == "PASS" for row in rows)
    if pass_count:
        rows[pass_count - 1]["boundary_marker"] = "LAST_PASS"
    if pass_count < len(rows):
        rows[pass_count]["boundary_marker"] = "FIRST_NON_PASS"
    return rows, pass_count


def select_candidates(
    run: WorkflowRun, config: dict[str, Any]
) -> dict[str, Any]:
    selection = config.get("selection", {})
    cdr_diversity_enabled = (
        "minimum_cdr_residue_differences" in selection
    )
    diversity_name = (
        "imgt_cdr_absolute_residue_diversity"
        if cdr_diversity_enabled
        else "legacy_whole_sequence_normalized_distance"
    )
    method = (
        f"hierarchical_pareto_then_{diversity_name}"
        if "objective_tiers" in selection
        else f"pareto_then_{diversity_name}"
    )
    tiers = _objective_tiers(selection)
    objectives = [
        objective
        for tier in tiers
        for objective in tier.objectives
    ]
    shadow_tools = {
        result.tool_name
        for assessment in run.assessments
        for result in assessment.tool_results
        if result.decision_role == "shadow"
    }
    shadow_objectives = [
        objective.reference
        for objective in objectives
        if objective.tool in shadow_tools
    ]
    if shadow_objectives:
        raise ValueError(
            "Shadow results cannot be selection objectives: "
            + ", ".join(shadow_objectives)
        )
    for objective in objectives:
        if objective.direction not in {"maximize", "minimize"}:
            raise ValueError(
                f"Invalid direction for {objective.reference}: "
                f"{objective.direction}"
            )

    hard_excluded_ids = {
        id(item)
        for item in run.assessments
        if item.decision in {ToolStatus.FAIL, ToolStatus.ERROR}
    }
    review_only: list[dict[str, Any]] = []
    review_only_ids: set[int] = set()
    for item in run.assessments:
        if id(item) in hard_excluded_ids:
            continue
        reasons: list[dict[str, Any]] = []
        for rule in selection.get("review_only_flags", []):
            expected = set(rule["flags"])
            for result in item.tool_results:
                if (
                    result.decision_role == "active"
                    and result.tool_name == rule["tool"]
                ):
                    matched = sorted(expected & set(result.flags))
                    if matched:
                        reasons.append(
                            {
                                "tool": result.tool_name,
                                "flags": matched,
                            }
                        )
        if reasons:
            review_only_ids.add(id(item))
            review_only.append(
                {
                    "candidate_id": item.candidate.candidate_id,
                    "reason": "evidence_requires_review",
                    "evidence": reasons,
                }
            )

    eligible = [
        item
        for item in run.assessments
        if id(item) not in hard_excluded_ids
        and id(item) not in review_only_ids
    ]
    rejected = [
        {
            "candidate_id": item.candidate.candidate_id,
            "reason": f"hard_workflow_decision:{item.decision.value}",
        }
        for item in run.assessments
        if id(item) in hard_excluded_ids
    ]
    if not eligible:
        return {
            "method": method,
            "weighted_total_score_used": False,
            "configured_objectives": [
                objective.reference for objective in objectives
            ],
            "active_objectives": [],
            "inactive_objectives": [],
            "selected": [],
            "review_only": review_only,
            "rejected": rejected,
            "message": (
                "No candidates are eligible for formal ranking; results remain "
                "available in the review-only and rejected routes."
            ),
        }
    active: list[Objective] = []
    inactive: list[dict[str, Any]] = []
    for objective in objectives:
        scored = [
            item for item in eligible if _score(item, objective) is not None
        ]
        if not scored:
            inactive.append(
                {
                    "objective": objective.reference,
                    "reason": "no_scores_model_wide",
                }
            )
        else:
            active.append(objective)

    active_references = {objective.reference for objective in active}
    active_tiers = [
        ObjectiveTier(
            tier.name,
            [
                objective
                for objective in tier.objectives
                if objective.reference in active_references
            ],
            tier.minimum_active_objectives,
        )
        for tier in tiers
    ]
    unmet_tiers = [
        {
            "tier": tier.name,
            "minimum_active_objectives": tier.minimum_active_objectives,
            "actual_active_objectives": len(tier.objectives),
        }
        for tier in active_tiers
        if len(tier.objectives) < tier.minimum_active_objectives
    ]
    active_tiers = [tier for tier in active_tiers if tier.objectives]
    if unmet_tiers:
        return {
            "method": "hierarchical_pareto_then_sequence_diversity",
            "weighted_total_score_used": False,
            "active_objectives": [item.reference for item in active],
            "inactive_objectives": inactive,
            "selected": [],
            "rejected": rejected,
            "unmet_required_tiers": unmet_tiers,
            "review_only": review_only,
            "message": (
                "Selection stopped because a required objective tier lacks "
                "enough model-wide scores."
            ),
        }

    hierarchical = "objective_tiers" in selection
    missing_tier_scores_ranked_last: list[dict[str, Any]] = []
    if hierarchical:
        comparable = []
        for item in eligible:
            insufficient_required: list[dict[str, Any]] = []
            for tier in active_tiers:
                if tier.minimum_active_objectives <= 0:
                    continue
                actual = sum(
                    _score(item, objective) is not None
                    for objective in tier.objectives
                )
                if actual < tier.minimum_active_objectives:
                    insufficient_required.append(
                        {
                            "tier": tier.name,
                            "minimum_active_objectives": (
                                tier.minimum_active_objectives
                            ),
                            "actual_scored_objectives": actual,
                            "missing_objectives": [
                                objective.reference
                                for objective in tier.objectives
                                if _score(item, objective) is None
                            ],
                        }
                    )
            if insufficient_required:
                review_only.append(
                    {
                        "candidate_id": item.candidate.candidate_id,
                        "reason": "insufficient_required_tier_scores",
                        "evidence": insufficient_required,
                    }
                )
            else:
                comparable.append(item)
    else:
        comparable = [
            item
            for item in eligible
            if all(
                _score(item, objective) is not None
                for objective in active
            )
        ]
        comparable_ids = {id(item) for item in comparable}
        for item in eligible:
            if id(item) in comparable_ids:
                continue
            missing = [
                objective.reference
                for objective in active
                if _score(item, objective) is None
            ]
            rejected.append(
                {
                    "candidate_id": item.candidate.candidate_id,
                    "reason": "missing_active_objective_scores",
                    "missing_objectives": missing,
                }
            )

    if not comparable or not active_tiers:
        return {
            "method": method,
            "weighted_total_score_used": False,
            "active_objectives": [item.reference for item in active],
            "inactive_objectives": inactive,
            "selected": [],
            "rejected": rejected,
            "review_only": review_only,
            "message": "No comparable candidates or no active dimensions.",
        }

    rank_vectors: dict[str, list[int]] = {
        item.candidate.candidate_id: [] for item in comparable
    }
    groups = [comparable]
    for tier in active_tiers:
        next_groups: list[list[CandidateAssessment]] = []
        for group in groups:
            complete = [
                item
                for item in group
                if all(
                    _score(item, objective) is not None
                    for objective in tier.objectives
                )
            ]
            incomplete = [
                item for item in group if item not in complete
            ]
            highest_rank = 0
            if complete:
                tier_ranks = non_dominated_ranks(
                    complete, tier.objectives
                )
                highest_rank = max(tier_ranks.values())
                for item in complete:
                    rank_vectors[item.candidate.candidate_id].append(
                        tier_ranks[item.candidate.candidate_id]
                    )
                for rank in sorted(set(tier_ranks.values())):
                    next_groups.append(
                        [
                            item
                            for item in complete
                            if tier_ranks[
                                item.candidate.candidate_id
                            ] == rank
                        ]
                    )
            if incomplete:
                incomplete_rank = highest_rank + 1
                for item in incomplete:
                    missing = [
                        objective.reference
                        for objective in tier.objectives
                        if _score(item, objective) is None
                    ]
                    rank_vectors[item.candidate.candidate_id].append(
                        incomplete_rank
                    )
                    missing_tier_scores_ranked_last.append(
                        {
                            "candidate_id": (
                                item.candidate.candidate_id
                            ),
                            "tier": tier.name,
                            "assigned_rank": incomplete_rank,
                            "missing_objectives": missing,
                        }
                    )
                next_groups.append(incomplete)
        groups = next_groups

    max_candidates = int(selection.get("max_candidates", len(comparable)))
    minimum_distance = float(
        selection.get("minimum_sequence_distance", 0.08)
    )
    minimum_cdr_differences = (
        int(selection["minimum_cdr_residue_differences"])
        if cdr_diversity_enabled
        else None
    )
    selected_assessments: list[CandidateAssessment] = []
    unique_vectors = sorted(
        {tuple(vector) for vector in rank_vectors.values()}
    )
    for vector in unique_vectors:
        if len(selected_assessments) >= max_candidates:
            break
        front = sorted(
            [
                item
                for item in comparable
                if tuple(rank_vectors[item.candidate.candidate_id]) == vector
            ],
            key=lambda item: _continuous_tie_key(item, active),
        )
        chosen, front_rejected = _diverse_from_front(
            front,
            selected_assessments,
            max_candidates - len(selected_assessments),
            minimum_distance,
            minimum_cdr_differences,
        )
        selected_assessments.extend(chosen)
        rejected.extend(front_rejected)

    selected = []
    for item in selected_assessments:
        candidate_id = item.candidate.candidate_id
        vector = rank_vectors[candidate_id]
        selected.append(
            {
                "candidate_id": candidate_id,
                "pareto_rank": vector[0],
                "priority_rank_vector": vector,
                "tier_ranks": {
                    tier.name: rank
                    for tier, rank in zip(active_tiers, vector, strict=True)
                },
                "scores": {
                    objective.reference: _score(item, objective)
                    for objective in active
                },
            }
        )
    full_ranking, pass_count = _full_ranking(
        run=run,
        active=active,
        active_tiers=active_tiers,
        rank_vectors=rank_vectors,
        selected_assessments=selected_assessments,
        review_only=review_only,
        rejected=rejected,
    )
    sensitivity: list[dict[str, int]] = []
    if cdr_diversity_enabled:
        ordered_comparable = sorted(
            comparable,
            key=lambda item: (
                tuple(rank_vectors[item.candidate.candidate_id]),
                _continuous_tie_key(item, active),
            ),
        )
        for threshold in range(0, 6):
            sensitivity_selected: list[CandidateAssessment] = []
            for item in ordered_comparable:
                if len(sensitivity_selected) >= max_candidates:
                    break
                differences = [
                    imgt_cdr_absolute_differences(item, other)
                    for other in sensitivity_selected
                ]
                if all(
                    value is not None and value["total"] >= threshold
                    for value in differences
                ):
                    sensitivity_selected.append(item)
            sensitivity.append(
                {
                    "minimum_imgt_cdr_residue_differences": threshold,
                    "selected_count": len(sensitivity_selected),
                }
            )

    return {
        "method": method,
        "weighted_total_score_used": False,
        "active_objectives": [item.reference for item in active],
        "active_objective_tiers": [
            {
                "name": tier.name,
                "objectives": [
                    objective.reference for objective in tier.objectives
                ],
            }
            for tier in active_tiers
        ],
        "inactive_objectives": inactive,
        "diversity_metric": diversity_name,
        "minimum_sequence_distance_legacy": (
            minimum_distance if not cdr_diversity_enabled else None
        ),
        "minimum_cdr_residue_differences": minimum_cdr_differences,
        "cdr_difference_definition": (
            "IMGT-aligned CDR1/2/3 absolute residue mismatches; substitution, "
            "insertion and deletion each count as one"
            if cdr_diversity_enabled
            else None
        ),
        "cdr_threshold_sensitivity": sensitivity,
        "max_candidates": max_candidates,
        "missing_tier_scores_ranked_last": (
            missing_tier_scores_ranked_last
        ),
        "selected": selected,
        "review_only": review_only,
        "rejected": rejected,
        "full_ranking": full_ranking,
        "pass_count": pass_count,
        "pass_boundary_after_global_rank": pass_count,
        "message": (
            "Earlier Pareto tiers take precedence; IMGT-aligned CDR1/2/3 "
            "absolute residue diversity is applied after the complete priority "
            "rank vector. All tested candidates remain in full_ranking."
        ),
    }


def write_selection_report(
    selection: dict[str, Any], run_dir: str | Path
) -> None:
    output_dir = Path(run_dir)
    with (output_dir / "selection.json").open("w", encoding="utf-8") as handle:
        json.dump(selection, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
    with (output_dir / "selection_all_candidates.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        fieldnames = [
            "global_rank",
            "candidate_id",
            "final_status",
            "route",
            "boundary_marker",
            "selection_order",
            "priority_rank_vector",
            "tier_ranks",
            "CDR1",
            "CDR2",
            "CDR3",
            "nearest_selected_candidate_id",
            "imgt_cdr_differences_to_nearest_selected",
            "scores",
            "reasons",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in selection.get("full_ranking", []):
            writer.writerow(
                {
                    key: (
                        json.dumps(item.get(key), ensure_ascii=False)
                        if key
                        in {
                            "priority_rank_vector",
                            "tier_ranks",
                            "imgt_cdr_differences_to_nearest_selected",
                            "scores",
                            "reasons",
                        }
                        else item.get(key)
                    )
                    for key in fieldnames
                }
            )

    with (output_dir / "selection.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "candidate_id",
                "pareto_rank",
                "priority_rank_vector",
                "tier_ranks",
            ],
        )
        writer.writeheader()
        for item in selection.get("selected", []):
            writer.writerow(
                {
                    "candidate_id": item["candidate_id"],
                    "pareto_rank": item["pareto_rank"],
                    "priority_rank_vector": json.dumps(
                        item.get("priority_rank_vector", []),
                        ensure_ascii=False,
                    ),
                    "tier_ranks": json.dumps(
                        item.get("tier_ranks", {}),
                        ensure_ascii=False,
                        sort_keys=True,
                    ),
                }
            )
