from __future__ import annotations

import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

from drug_agent_vhh.models import Candidate, TaskContext, ToolStatus
from drug_agent_vhh.tools.configured_model import ConfiguredModelTool


FAKE_BATCH_RUNNER = r"""
import argparse
import hashlib
import json

parser = argparse.ArgumentParser()
parser.add_argument("--batch-request", required=True)
parser.add_argument("--batch-response", required=True)
args = parser.parse_args()
with open(args.batch_request, encoding="utf-8") as handle:
    request = json.load(handle)
results = {}
for candidate in request["candidates"]:
    digest = hashlib.sha256(candidate["sequence"].encode("utf-8")).hexdigest()
    results[candidate["candidate_id"]] = {
        "candidate_sequence_sha256": digest,
        "status": "PASS",
        "scores": {"value": 0.75},
        "evidence": {"fake": True},
        "flags": [],
        "artifacts": [],
        "message": "fake batch result",
    }
with open(args.batch_response, "w", encoding="utf-8") as handle:
    json.dump({"results": results, "batch_evidence": {"fake": True}}, handle)
"""


class BatchPrepareTest(unittest.TestCase):
    def test_one_batch_response_is_mapped_back_to_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            runner = temporary / "fake_runner.py"
            runner.write_text(textwrap.dedent(FAKE_BATCH_RUNNER), encoding="utf-8")
            artifact_root = temporary / "artifacts"
            tool = ConfiguredModelTool(
                "rp3net",
                {
                    "enabled": True,
                    "integration_state": "ready",
                    "version": "test",
                    "python": sys.executable,
                    "runner_path": str(runner),
                    "batch_prepare": True,
                    "required_paths": [],
                    "required_files": [],
                    "parameters": {},
                    "thresholds": {},
                    "paths": {},
                },
            )
            candidates = [
                Candidate("first", "C" + "A" * 118 + "C"),
                Candidate("second", "C" + "D" * 118 + "C"),
            ]
            context = TaskContext(
                "PVRIG",
                "PVRL2",
                "block",
                "VHH",
                config={"workflow": {"model_artifact_root": str(artifact_root)}},
                run_id="batch-test",
            )
            tool.prepare(candidates, context)
            results = [tool.evaluate(candidate, context) for candidate in candidates]

        self.assertEqual([result.status for result in results], [ToolStatus.PASS] * 2)
        self.assertEqual([result.scores["value"] for result in results], [0.75] * 2)
        self.assertTrue(all(result.evidence["batch_evidence"]["fake"] for result in results))

    def test_digest_mismatch_returns_traceable_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary = Path(temporary_directory)
            runner = temporary / "fake_runner.py"
            runner.write_text(textwrap.dedent(FAKE_BATCH_RUNNER), encoding="utf-8")
            tool = ConfiguredModelTool(
                "rp3net",
                {
                    "enabled": True,
                    "integration_state": "ready",
                    "version": "test",
                    "python": sys.executable,
                    "runner_path": str(runner),
                    "batch_prepare": True,
                    "required_paths": [],
                    "required_files": [],
                    "parameters": {},
                    "thresholds": {},
                    "paths": {},
                },
            )
            candidate = Candidate("candidate", "C" + "A" * 118 + "C")
            context = TaskContext(
                "PVRIG",
                "PVRL2",
                "block",
                "VHH",
                config={
                    "workflow": {
                        "model_artifact_root": str(temporary / "artifacts")
                    }
                },
                run_id="digest-test",
            )
            tool.prepare([candidate], context)
            assert tool._batch_results is not None
            tool._batch_results["candidate"]["candidate_sequence_sha256"] = "0" * 64
            result = tool.evaluate(candidate, context)

        self.assertEqual(result.status, ToolStatus.ERROR)
        self.assertIn("batch_candidate_digest_mismatch", result.flags)


if __name__ == "__main__":
    unittest.main()
