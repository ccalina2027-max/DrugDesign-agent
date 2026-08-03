from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from drug_agent_vhh.config import DEFAULT_CONFIG, validate_config
from drug_agent_vhh.io import read_fasta
from drug_agent_vhh.models import TaskContext, ToolResult, ToolStatus
from drug_agent_vhh.tools import SequenceQCTool
from drug_agent_vhh.workflow import DeterministicWorkflow, aggregate_decision


def context() -> TaskContext:
    project = DEFAULT_CONFIG["project"]
    return TaskContext(
        target=project["target"],
        ligand=project["ligand"],
        intended_mechanism=project["intended_mechanism"],
        molecular_format=project["molecular_format"],
        config=DEFAULT_CONFIG,
    )


class ReviewFixesTest(unittest.TestCase):
    def test_all_skipped_results_remain_skipped(self) -> None:
        result = ToolResult(
            tool_name="not_applicable",
            tool_version="test",
            stage="test",
            status=ToolStatus.SKIPPED,
        )
        self.assertEqual(
            aggregate_decision([result]),
            ToolStatus.SKIPPED,
        )

    def test_duplicate_tool_names_are_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "must be unique"):
            DeterministicWorkflow(
                tools=[SequenceQCTool(), SequenceQCTool()],
                context=context(),
                pipeline_version="test",
            )

    def test_unsafe_fasta_id_is_normalized_and_preserved(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "input.fasta"
            path.write_text(
                ">../../unsafe_candidate original description\nCAAAC\n",
                encoding="utf-8",
            )
            candidate = read_fasta(path)[0]
        self.assertEqual(candidate.candidate_id, "unsafe_candidate")
        self.assertEqual(
            candidate.metadata["original_fasta_id"],
            "../../unsafe_candidate",
        )
        self.assertEqual(candidate.description, "original description")

    def test_ids_colliding_after_normalization_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "collision.fasta"
            path.write_text(
                ">a/b\nCAAAC\n>a_b\nCAAAC\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "remain unique"):
                read_fasta(path)

    def test_missing_required_project_config_is_rejected(self) -> None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
        del config["project"]["ligand"]
        with self.assertRaisesRegex(ValueError, "ligand"):
            validate_config(config)

    def test_duplicate_objective_tier_names_are_rejected(self) -> None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
        config["selection"] = {
            "objective_tiers": [
                {"name": "target", "objectives": []},
                {"name": "target", "objectives": []},
            ]
        }
        with self.assertRaisesRegex(ValueError, "duplicate name"):
            validate_config(config)

    def test_tier_minimum_cannot_exceed_objective_count(self) -> None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
        config["selection"] = {
            "objective_tiers": [
                {
                    "name": "target",
                    "minimum_active_objectives": 2,
                    "objectives": [
                        {
                            "tool": "boltz2",
                            "score": "iptm",
                            "direction": "maximize",
                        }
                    ],
                }
            ]
        }
        with self.assertRaisesRegex(ValueError, "must be between"):
            validate_config(config)

    def test_review_only_flags_must_be_non_empty_strings(self) -> None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
        config["selection"] = {
            "review_only_flags": [
                {
                    "tool": "boltz2",
                    "flags": [],
                }
            ]
        }
        with self.assertRaisesRegex(ValueError, "non-empty list"):
            validate_config(config)

    def test_invalid_sequence_qc_range_is_rejected(self) -> None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
        config["sequence_qc"]["minimum_length"] = 150
        config["sequence_qc"]["maximum_length"] = 100
        with self.assertRaisesRegex(ValueError, "maximum_length"):
            validate_config(config)


if __name__ == "__main__":
    unittest.main()
