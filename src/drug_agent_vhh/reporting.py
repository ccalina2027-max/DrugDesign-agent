from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

from .models import WorkflowRun


def write_reports(run: WorkflowRun, run_dir: str | Path) -> None:
    output_dir = Path(run_dir)
    decisions = Counter(
        assessment.decision.value for assessment in run.assessments
    )
    summary = {
        "run_id": run.run_id,
        "candidate_count": len(run.assessments),
        "decision_counts": dict(decisions),
        "candidates": [
            {
                "candidate_id": assessment.candidate.candidate_id,
                "decision": assessment.decision.value,
                "tool_statuses": {
                    result.tool_name: result.status.value
                    for result in assessment.tool_results
                },
                "active_tool_statuses": {
                    result.tool_name: result.status.value
                    for result in assessment.tool_results
                    if result.decision_role == "active"
                },
                "shadow_tool_statuses": {
                    result.tool_name: result.status.value
                    for result in assessment.tool_results
                    if result.decision_role == "shadow"
                },
            }
            for assessment in run.assessments
        ],
    }
    with (output_dir / "summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
        handle.write("\n")

    with (output_dir / "summary.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "candidate_id",
                "decision",
                *[tool.tool_name for tool in _unique_tools(run)],
            ],
        )
        writer.writeheader()
        for assessment in run.assessments:
            row = {
                "candidate_id": assessment.candidate.candidate_id,
                "decision": assessment.decision.value,
            }
            row.update(
                {
                    result.tool_name: result.status.value
                    for result in assessment.tool_results
                }
            )
            writer.writerow(row)


def _unique_tools(run: WorkflowRun):
    seen = {}
    for assessment in run.assessments:
        for result in assessment.tool_results:
            seen.setdefault(result.tool_name, result)
    return list(seen.values())
