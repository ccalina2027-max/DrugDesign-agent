from __future__ import annotations

import sys
import unittest
from pathlib import Path


RUNNERS = (
    Path(__file__).resolve().parents[1]
    / "src"
    / "drug_agent_vhh"
    / "runners"
)
sys.path.insert(0, str(RUNNERS))

import numpy as np

from esmc_sequence_risk_runner import _cache_key, _calibrate_from_reference


class ESMCSequenceRiskRunnerUnitTest(unittest.TestCase):
    def test_cache_key_is_deterministic_and_sequence_specific(self) -> None:
        parameters = {
            "pll_mode": "masked_marginal",
            "layer": 27,
            "pooling": "mean_non_special_residues",
            "dtype": "bfloat16",
        }
        first = _cache_key("a" * 64, parameters)
        self.assertEqual(first, _cache_key("a" * 64, dict(parameters)))
        self.assertNotEqual(first, _cache_key("b" * 64, parameters))

    def test_mathematical_parameter_change_invalidates_cache(self) -> None:
        base = {
            "pll_mode": "masked_marginal",
            "layer": 27,
            "pooling": "mean_non_special_residues",
            "dtype": "bfloat16",
        }
        changed = dict(base)
        changed["layer"] = "final"
        self.assertNotEqual(_cache_key("a" * 64, base), _cache_key("a" * 64, changed))

    def test_empirical_calibration_has_interpretable_directions(self) -> None:
        reference = {
            "natural_embeddings": np.asarray([[1.0, 0.0], [0.9, 0.1]], dtype=np.float32),
            "natural_plls": np.asarray([-2.0, -1.0], dtype=np.float32),
            "natural_loo_cosine_distances": np.asarray([0.01, 0.02], dtype=np.float32),
            "residue_log_probability_threshold": np.asarray([-3.0], dtype=np.float32),
        }
        calibrated = _calibrate_from_reference(
            reference,
            np.asarray([1.0, 0.0], dtype=np.float32),
            np.asarray([-4.0, -2.0], dtype=np.float32),
            -1.5,
        )
        self.assertEqual(calibrated["vhh_plausibility_percentile"], 50.0)
        self.assertEqual(calibrated["low_likelihood_residue_fraction"], 0.5)
        self.assertEqual(calibrated["vhh_embedding_ood_risk"], 0.0)


if __name__ == "__main__":
    unittest.main()
