from __future__ import annotations

import unittest

from drug_agent_vhh.config import DEFAULT_CONFIG
from drug_agent_vhh.models import Candidate, TaskContext, ToolStatus
from drug_agent_vhh.tools import SequenceQCTool


def context() -> TaskContext:
    project = DEFAULT_CONFIG["project"]
    return TaskContext(
        target=project["target"],
        ligand=project["ligand"],
        intended_mechanism=project["intended_mechanism"],
        molecular_format=project["molecular_format"],
        config=DEFAULT_CONFIG,
    )


class SequenceQCToolTest(unittest.TestCase):
    def test_public_vhh_sequence_is_accepted(self) -> None:
        candidate = Candidate(
            candidate_id="PVRIG-A11",
            sequence=(
                "QLQLVESGGGLVQPGGSLRLSCAASGFTDDYYAIGWFRQAPGKEREGVSCISGSGG"
                "STNYEDSVKGRFAISRDN"
                "AKNMVYLQMNDLKPEDTAVYYCAADPFWSAPCTGHNDRYFDVWGQGTLVTVSS"
            ),
        )
        result = SequenceQCTool().evaluate(candidate, context())
        self.assertIn(result.status, {ToolStatus.PASS, ToolStatus.WARNING})
        self.assertEqual(result.scores["invalid_amino_acid_count"], 0)
        self.assertGreaterEqual(result.scores["cysteine_count"], 2)

    def test_invalid_amino_acid_fails(self) -> None:
        candidate = Candidate(
            candidate_id="invalid",
            sequence="C" + ("A" * 118) + "X" + "C",
        )
        result = SequenceQCTool().evaluate(candidate, context())
        self.assertEqual(result.status, ToolStatus.FAIL)
        self.assertIn("invalid_amino_acids:X", result.flags)

    def test_short_sequence_warns(self) -> None:
        candidate = Candidate(
            candidate_id="short",
            sequence="C" + ("A" * 80) + "C",
        )
        result = SequenceQCTool().evaluate(candidate, context())
        self.assertEqual(result.status, ToolStatus.WARNING)


if __name__ == "__main__":
    unittest.main()
