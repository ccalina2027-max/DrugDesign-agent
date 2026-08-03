from __future__ import annotations

import sys
import unittest
from pathlib import Path


RUNNERS = Path(__file__).resolve().parents[1] / "src" / "drug_agent_vhh" / "runners"
sys.path.insert(0, str(RUNNERS))

from structure_stability import aggregate_structure_samples


class StructureStabilityTest(unittest.TestCase):
    def test_five_seed_stable_intended_interface_uses_continuous_iptm(self) -> None:
        samples = []
        for seed in range(1, 6):
            samples.append(
                {
                    "success": True,
                    "seed": seed,
                    "sample_index": 0,
                    "scores": {
                        "iptm": 0.30 + seed * 0.01,
                        "confidence_score": 0.60,
                        "blocking_interface_coverage": 0.50,
                        "binding_epitope_interface_fraction": 0.70,
                        "pvrl2_steric_overlap_vhh_residue_fraction": 0.20,
                    },
                    "blocking_evidence": {
                        "state": (
                            "INTERFACE_COMPETITION_SUPPORTED"
                            if seed <= 4
                            else "INTERFACE_COMPETITION_REVIEW"
                        ),
                        "target_contact_uniprot_positions": [60, 61, 62],
                        "candidate_ca_coordinates_in_reference_target_frame": {
                            "1": [0.0, 0.0, 0.0],
                            "2": [1.0, 0.0, 0.0],
                            "3": [2.0, 0.0, 0.0],
                        },
                    },
                }
            )

        scores, evidence, flags = aggregate_structure_samples(samples, {})

        self.assertEqual(
            evidence["state"],
            "STABLE_INTENDED_INTERFACE_SUPPORT",
        )
        self.assertAlmostEqual(scores["iptm_median"], 0.33)
        self.assertAlmostEqual(
            scores["intended_interface_support_fraction"], 0.8
        )
        self.assertAlmostEqual(
            scores["dominant_pose_cluster_fraction"], 1.0
        )
        self.assertIn(
            "low_interface_iptm_median_continuous_reference", flags
        )
        self.assertNotIn(
            "structural_ensemble_unstable_interface", flags
        )


if __name__ == "__main__":
    unittest.main()
