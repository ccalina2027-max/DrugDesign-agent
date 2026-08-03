import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from drug_agent_vhh.runners.esmc_sequence_risk_runner import (
    CHECKPOINT_SHA256,
    D_MODEL,
    _apply_task_heads,
    _load_task_heads,
    _sigmoid,
)


def linear_payload(task: str) -> dict:
    coefficient = np.zeros(D_MODEL, dtype=float)
    coefficient[0] = 1.0
    payload = {
        "head_id": f"test_{task}",
        "task": task,
        "feature_contract": {
            "checkpoint_sha256": CHECKPOINT_SHA256,
            "layer": 27,
            "pooling": "mean_non_special_residues",
            "dimension": D_MODEL,
        },
        "model": {
            "scaler_mean": [0.0] * D_MODEL,
            "scaler_scale": [1.0] * D_MODEL,
            "coefficient": coefficient.tolist(),
            "intercept": 1.0,
        },
    }
    return payload


class ESMCTaskHeadTests(unittest.TestCase):
    def test_tm_task_head_prediction_has_interval(self):
        payload = linear_payload("predicted_apparent_tm_c")
        payload["uncertainty"] = {
            "half_width_c": 5.0,
            "external_observed_coverage": 0.9,
        }
        embedding = np.zeros(D_MODEL, dtype=np.float32)
        embedding[0] = 2.0
        scores, evidence, flags = _apply_task_heads(
            {
                "tm": {
                    "artifact": "/tmp/test.json",
                    "artifact_sha256": "abc",
                    "payload": payload,
                }
            },
            embedding,
        )
        self.assertAlmostEqual(scores["predicted_apparent_tm_c"], 3.0)
        self.assertAlmostEqual(scores["predicted_apparent_tm_pi90_low_c"], -2.0)
        self.assertAlmostEqual(scores["predicted_apparent_tm_pi90_high_c"], 8.0)
        self.assertEqual(evidence["tm"]["prediction"]["state"], "ESTIMATE_WITH_WIDE_INTERVAL")
        self.assertEqual(flags, [])

    def test_domain_head_emits_three_state_unknown(self):
        payload = linear_payload("vhh_source_domain_probability")
        payload["model"]["coefficient"] = [0.0] * D_MODEL
        payload["model"]["intercept"] = 0.0
        payload["three_state_decision"] = {
            "alpha": 0.1,
            "nonconformity_human_vh": [0.1, 0.2, 0.3],
            "nonconformity_vhh": [0.1, 0.2, 0.3],
        }
        scores, evidence, flags = _apply_task_heads(
            {
                "domain": {
                    "artifact": "/tmp/test.json",
                    "artifact_sha256": "abc",
                    "payload": payload,
                }
            },
            np.zeros(D_MODEL, dtype=np.float32),
        )
        self.assertAlmostEqual(scores["vhh_source_domain_probability"], 0.5)
        self.assertEqual(evidence["domain"]["prediction"]["state"], "UNKNOWN")
        self.assertEqual(flags, ["source_domain_head_unknown"])

    def test_task_head_loader_verifies_digest_and_contract(self):
        payload = linear_payload("predicted_apparent_tm_c")
        payload["uncertainty"] = {"half_width_c": 1.0}
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "head.json"
            path.write_text(json.dumps(payload), encoding="utf-8")
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            loaded = _load_task_heads(
                {"tm": {"artifact": str(path), "sha256": digest}}, {"layer": 27}
            )
            self.assertEqual(loaded["tm"]["artifact_sha256"], digest)
            with self.assertRaisesRegex(RuntimeError, "SHA256 mismatch"):
                _load_task_heads(
                    {"tm": {"artifact": str(path), "sha256": "0" * 64}},
                    {"layer": 27},
                )

    def test_sigmoid_is_stable_for_extreme_values(self):
        self.assertAlmostEqual(_sigmoid(1000.0), 1.0)
        self.assertAlmostEqual(_sigmoid(-1000.0), 0.0)


if __name__ == "__main__":
    unittest.main()
