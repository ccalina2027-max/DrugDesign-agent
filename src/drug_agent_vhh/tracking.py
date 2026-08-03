from __future__ import annotations

import json
from pathlib import Path

from .models import WorkflowRun


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


class RunStore:
    """Persist a complete electronic record for one workflow execution."""

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)

    def save(self, run: WorkflowRun) -> Path:
        run_dir = self.root / run.run_id
        candidate_dir = run_dir / "candidates"
        candidate_dir.mkdir(parents=True, exist_ok=False)

        write_json(
            run_dir / "manifest.json",
            {
                "run_id": run.run_id,
                "context": run.to_dict()["context"],
                **run.manifest,
            },
        )
        for assessment in run.assessments:
            write_json(
                candidate_dir
                / f"{assessment.candidate.candidate_id}.json",
                assessment.to_dict(),
            )
        return run_dir
