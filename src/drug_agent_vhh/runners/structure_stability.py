from __future__ import annotations

import itertools
import math
import statistics
from typing import Any


def _numeric(sample: dict[str, Any], key: str) -> float | None:
    value = sample.get("scores", {}).get(key)
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    return None


def _percentile(values: list[float], fraction: float) -> float:
    ordered = sorted(values)
    if not ordered:
        raise ValueError("A percentile requires at least one value")
    position = (len(ordered) - 1) * fraction
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    weight = position - lower
    return ordered[lower] * (1.0 - weight) + ordered[upper] * weight


def _summary(values: list[float]) -> tuple[float, float]:
    return statistics.median(values), _percentile(values, 0.75) - _percentile(
        values, 0.25
    )


def _contact_set(sample: dict[str, Any]) -> set[int]:
    return {
        int(value)
        for value in sample.get("blocking_evidence", {}).get(
            "target_contact_uniprot_positions", []
        )
    }


def _jaccard(left: set[int], right: set[int]) -> float:
    union = left | right
    if not union:
        return 1.0
    return len(left & right) / len(union)


def _pose_rmsd(left: dict[str, Any], right: dict[str, Any]) -> float:
    import numpy as np

    common = sorted(set(left) & set(right), key=int)
    if len(common) < 3:
        return float("inf")
    left_coordinates = np.asarray([left[key] for key in common], dtype=float)
    right_coordinates = np.asarray([right[key] for key in common], dtype=float)
    return float(
        np.sqrt(
            np.mean(
                np.sum((left_coordinates - right_coordinates) ** 2, axis=1)
            )
        )
    )


def _pose_coordinates(sample: dict[str, Any]) -> dict[str, Any]:
    value = sample.get("blocking_evidence", {}).get(
        "candidate_ca_coordinates_in_reference_target_frame", {}
    )
    return value if isinstance(value, dict) else {}


def _connected_components(adjacency: list[set[int]]) -> list[list[int]]:
    unseen = set(range(len(adjacency)))
    components: list[list[int]] = []
    while unseen:
        start = min(unseen)
        stack = [start]
        unseen.remove(start)
        component: list[int] = []
        while stack:
            node = stack.pop()
            component.append(node)
            neighbors = adjacency[node] & unseen
            unseen -= neighbors
            stack.extend(sorted(neighbors, reverse=True))
        components.append(sorted(component))
    return components


def aggregate_structure_samples(
    samples: list[dict[str, Any]],
    thresholds: dict[str, object],
) -> tuple[dict[str, float | int], dict[str, Any], list[str]]:
    """Aggregate Boltz samples without turning agreement into accuracy.

    The operational state separates robust intended-interface support,
    provisional intended-interface support, a stable alternative interface,
    instability and insufficient data.  Thresholds are deliberately exposed
    in configuration because they are not calibrated to PVRIG wet-lab labels.
    """
    successful = [
        sample
        for sample in samples
        if sample.get("success") is True
        and isinstance(sample.get("scores"), dict)
        and isinstance(sample.get("blocking_evidence"), dict)
    ]
    minimum_successful = int(
        thresholds.get("ensemble_minimum_successful_samples", 5)
    )
    minimum_seed_coverage = int(
        thresholds.get("ensemble_minimum_seed_coverage", 4)
    )
    contact_jaccard_threshold = float(
        thresholds.get("ensemble_pose_contact_jaccard_threshold", 0.50)
    )
    pose_rmsd_threshold = float(
        thresholds.get("ensemble_pose_rmsd_threshold_angstrom", 8.0)
    )
    stable_cluster_fraction = float(
        thresholds.get("ensemble_stable_dominant_cluster_fraction", 0.60)
    )
    stable_cluster_seeds = int(
        thresholds.get("ensemble_stable_cluster_seed_coverage", 4)
    )
    intended_fraction_threshold = float(
        thresholds.get("ensemble_intended_support_fraction", 0.60)
    )
    provisional_fraction_threshold = float(
        thresholds.get("ensemble_provisional_intended_support_fraction", 0.40)
    )
    provisional_seed_coverage = int(
        thresholds.get("ensemble_provisional_intended_seed_coverage", 3)
    )

    all_seeds = {int(sample["seed"]) for sample in successful}
    scores: dict[str, float | int] = {
        "ensemble_requested_sample_count": len(samples),
        "ensemble_successful_sample_count": len(successful),
        "ensemble_failed_sample_count": len(samples) - len(successful),
        "ensemble_seed_coverage": len(all_seeds),
    }
    evidence: dict[str, Any] = {
        "threshold_status": "provisional_uncalibrated_operational_thresholds",
        "thresholds": {
            "minimum_successful_samples": minimum_successful,
            "minimum_seed_coverage": minimum_seed_coverage,
            "pose_contact_jaccard": contact_jaccard_threshold,
            "pose_rmsd_angstrom": pose_rmsd_threshold,
            "stable_dominant_cluster_fraction": stable_cluster_fraction,
            "stable_cluster_seed_coverage": stable_cluster_seeds,
            "intended_support_fraction": intended_fraction_threshold,
            "provisional_intended_support_fraction": (
                provisional_fraction_threshold
            ),
            "provisional_intended_seed_coverage": provisional_seed_coverage,
        },
        "sample_failures": [
            {
                "seed": sample.get("seed"),
                "sample_index": sample.get("sample_index"),
                "error": sample.get("error", "unknown"),
            }
            for sample in samples
            if sample.get("success") is not True
        ],
        "interpretation": (
            "Cross-sample agreement reduces sensitivity to one stochastic "
            "structure draw but does not establish biological accuracy. A "
            "consistently wrong pose can still be stable."
        ),
    }
    flags: list[str] = []
    if (
        len(successful) < minimum_successful
        or len(all_seeds) < minimum_seed_coverage
    ):
        state = "INSUFFICIENT_SUCCESSFUL_SAMPLES"
        flags.append("structural_ensemble_insufficient_successful_samples")
        evidence["state"] = state
        return scores, evidence, flags

    summary_fields = {
        "confidence_score": "confidence_score",
        "iptm": "iptm",
        "protein_iptm": "protein_iptm",
        "complex_plddt": "complex_plddt",
        "blocking_interface_coverage": "blocking_interface_coverage",
        "binding_epitope_interface_fraction": (
            "binding_epitope_interface_fraction"
        ),
        "pvrl2_steric_overlap_vhh_residue_fraction": (
            "pvrl2_steric_overlap_vhh_residue_fraction"
        ),
    }
    for output_name, sample_name in summary_fields.items():
        values = [
            value
            for sample in successful
            if (value := _numeric(sample, sample_name)) is not None
        ]
        if values:
            median, iqr = _summary(values)
            scores[f"{output_name}_median"] = median
            scores[f"{output_name}_iqr"] = iqr

    pair_data: list[dict[str, Any]] = []
    adjacency = [set() for _ in successful]
    for left_index, right_index in itertools.combinations(
        range(len(successful)), 2
    ):
        left = successful[left_index]
        right = successful[right_index]
        contact_jaccard = _jaccard(_contact_set(left), _contact_set(right))
        pose_rmsd = _pose_rmsd(
            _pose_coordinates(left), _pose_coordinates(right)
        )
        same_cluster = (
            contact_jaccard >= contact_jaccard_threshold
            and pose_rmsd <= pose_rmsd_threshold
        )
        if same_cluster:
            adjacency[left_index].add(right_index)
            adjacency[right_index].add(left_index)
        pair_data.append(
            {
                "left": left_index,
                "right": right_index,
                "contact_jaccard": contact_jaccard,
                "pose_rmsd_angstrom": pose_rmsd,
                "same_cluster_edge": same_cluster,
            }
        )

    components = _connected_components(adjacency)
    components.sort(
        key=lambda component: (
            -len(component),
            tuple(
                (
                    int(successful[index]["seed"]),
                    int(successful[index]["sample_index"]),
                )
                for index in component
            ),
        )
    )
    dominant = components[0]
    dominant_seeds = {
        int(successful[index]["seed"]) for index in dominant
    }
    intended_indices = {
        index
        for index, sample in enumerate(successful)
        if sample.get("blocking_evidence", {}).get("state")
        == "INTERFACE_COMPETITION_SUPPORTED"
    }
    intended_seeds = {
        int(successful[index]["seed"]) for index in intended_indices
    }
    dominant_intended = set(dominant) & intended_indices
    dominant_fraction = len(dominant) / len(successful)
    dominant_seed_fraction = len(dominant_seeds) / len(all_seeds)
    intended_fraction = len(intended_indices) / len(successful)
    intended_seed_fraction = len(intended_seeds) / len(all_seeds)
    dominant_intended_fraction = (
        len(dominant_intended) / len(dominant) if dominant else 0.0
    )
    contact_jaccards = [
        float(item["contact_jaccard"]) for item in pair_data
    ]
    finite_pose_rmsds = [
        float(item["pose_rmsd_angstrom"])
        for item in pair_data
        if math.isfinite(float(item["pose_rmsd_angstrom"]))
    ]
    scores.update(
        {
            "dominant_pose_cluster_fraction": dominant_fraction,
            "dominant_pose_cluster_seed_fraction": dominant_seed_fraction,
            "dominant_pose_cluster_intended_support_fraction": (
                dominant_intended_fraction
            ),
            "intended_interface_support_fraction": intended_fraction,
            "intended_interface_support_seed_fraction": intended_seed_fraction,
            "median_pairwise_contact_jaccard": (
                statistics.median(contact_jaccards)
                if contact_jaccards
                else 1.0
            ),
            "median_pairwise_pose_rmsd_angstrom": (
                statistics.median(finite_pose_rmsds)
                if finite_pose_rmsds
                else 0.0
            ),
        }
    )

    stable_cluster = (
        dominant_fraction >= stable_cluster_fraction
        and len(dominant_seeds) >= stable_cluster_seeds
    )
    if (
        stable_cluster
        and dominant_intended_fraction >= intended_fraction_threshold
    ):
        state = "STABLE_INTENDED_INTERFACE_SUPPORT"
    elif (
        intended_fraction >= provisional_fraction_threshold
        and len(intended_seeds) >= provisional_seed_coverage
    ):
        state = "PROVISIONAL_INTENDED_INTERFACE_SUPPORT"
        flags.append(
            "structural_ensemble_provisional_intended_interface_support"
        )
    elif stable_cluster:
        state = "STABLE_OTHER_PVRIG_INTERFACE"
        flags.append("structural_ensemble_stable_other_interface")
    else:
        state = "UNSTABLE_INTERFACE"
        flags.append("structural_ensemble_unstable_interface")

    if "iptm_median" in scores and scores["iptm_median"] < float(
        thresholds.get("interface_iptm_warning", 0.5)
    ):
        flags.append("low_interface_iptm_median_continuous_reference")
    evidence.update(
        {
            "state": state,
            "dominant_component_indices": dominant,
            "dominant_component_seed_count": len(dominant_seeds),
            "intended_support_seed_count": len(intended_seeds),
            "components": components,
            "pairwise_comparison_count": len(pair_data),
            "pairwise_comparisons": pair_data,
        }
    )
    return scores, evidence, flags
