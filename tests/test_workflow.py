from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from drug_agent_vhh.config import DEFAULT_CONFIG
from drug_agent_vhh.models import (
    Candidate,
    TaskContext,
    ToolResult,
    ToolStatus,
)
from drug_agent_vhh.reporting import write_reports
from drug_agent_vhh.tools import SequenceQCTool
from drug_agent_vhh.tracking import RunStore
from drug_agent_vhh.workflow import (
    DeterministicWorkflow,
    aggregate_decision,
)


class WorkflowTest(unittest.TestCase):
    def test_run_is_persisted_with_reports(self) -> None:
        project = DEFAULT_CONFIG["project"]
        context = TaskContext(
            target=project["target"],
            ligand=project["ligand"],
            intended_mechanism=project["intended_mechanism"],
            molecular_format=project["molecular_format"],
            config=DEFAULT_CONFIG,
        )
        workflow = DeterministicWorkflow(
            tools=[SequenceQCTool()],
            context=context,
            pipeline_version="test",
        )
        candidates = [
            Candidate(
                candidate_id="candidate-1",
                sequence="C" + ("A" * 118) + "C",
            )
        ]
        run = workflow.run(candidates)
        self.assertEqual(len(run.assessments), 1)
        self.assertEqual(run.assessments[0].decision, ToolStatus.PASS)

        with tempfile.TemporaryDirectory() as temporary_directory:
            run_dir = RunStore(temporary_directory).save(run)
            write_reports(run, run_dir)
            self.assertTrue((Path(run_dir) / "manifest.json").is_file())
            self.assertTrue((Path(run_dir) / "summary.json").is_file())
            self.assertTrue((Path(run_dir) / "summary.csv").is_file())
            self.assertTrue(
                (Path(run_dir) / "candidates" / "candidate-1.json").is_file()
            )

    def test_only_configured_hard_gates_can_hard_exclude(self) -> None:
        qc_pass = ToolResult(
            tool_name="sequence_qc",
            tool_version="test",
            stage="sequence_qc",
            status=ToolStatus.PASS,
        )
        optional_error = ToolResult(
            tool_name="abnativ2",
            tool_version="test",
            stage="nativeness",
            status=ToolStatus.ERROR,
        )
        hard_error = ToolResult(
            tool_name="sequence_qc",
            tool_version="test",
            stage="sequence_qc",
            status=ToolStatus.ERROR,
        )

        self.assertEqual(
            aggregate_decision(
                [qc_pass, optional_error], {"sequence_qc", "anarcii"}
            ),
            ToolStatus.WARNING,
        )
        self.assertEqual(
            aggregate_decision(
                [hard_error, optional_error], {"sequence_qc", "anarcii"}
            ),
            ToolStatus.ERROR,
        )
        self.assertEqual(
            aggregate_decision([qc_pass, optional_error]),
            ToolStatus.ERROR,
        )


if __name__ == "__main__":
    unittest.main()
