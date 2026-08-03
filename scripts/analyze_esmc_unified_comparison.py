#!/usr/bin/env python3
"""Compare active VHH risk models with ESM-C shadow evidence.

The script never writes amino-acid sequences.  It keeps sequences only in memory
to calculate aggregate diversity statistics and emits sequence SHA256 digests.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from statistics import median
from typing import Any, Iterable


PAIR_SPECS = [
    (
        "rp3net_vs_esmc_expression_transfer",
        "rp3_expression_probability",
        "esmc_expression_transfer_probability",
        "maximize",
        "maximize",
    ),
    (
        "tnp_risk_vs_esmc_apparent_tm",
        "tnp_developability_risk_count",
        "esmc_predicted_apparent_tm_c",
        "minimize",
        "maximize",
    ),
    (
        "abnativ_vhh2_vs_esmc_vhh_source_domain",
        "abnativ_vhh2_nativeness",
        "esmc_vhh_source_domain_probability",
        "maximize",
        "maximize",
    ),
]

CORRELATION_SPECS = PAIR_SPECS + [
    (
        "abnativ_vh2_vs_esmc_vhh_source_domain",
        "abnativ_vh2_nativeness",
        "esmc_vhh_source_domain_probability",
        "maximize",
        "maximize",
    ),
    (
        "rp3net_vs_esmc_zero_shot_pll",
        "rp3_expression_probability",
        "esmc_pll_per_residue",
        "maximize",
        "maximize",
    ),
    (
        "tnp_risk_vs_esmc_zero_shot_pll",
        "tnp_developability_risk_count",
        "esmc_pll_per_residue",
        "minimize",
        "maximize",
    ),
    (
        "abnativ_vhh2_vs_esmc_zero_shot_pll",
        "abnativ_vhh2_nativeness",
        "esmc_pll_per_residue",
        "maximize",
        "maximize",
    ),
    (
        "rp3net_vs_esmc_embedding_ood_risk",
        "rp3_expression_probability",
        "esmc_embedding_ood_risk",
        "maximize",
        "minimize",
    ),
    (
        "tnp_risk_vs_esmc_embedding_ood_risk",
        "tnp_developability_risk_count",
        "esmc_embedding_ood_risk",
        "minimize",
        "minimize",
    ),
    (
        "abnativ_vhh2_vs_esmc_embedding_ood_risk",
        "abnativ_vhh2_nativeness",
        "esmc_embedding_ood_risk",
        "maximize",
        "minimize",
    ),
]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")


def _tool_map(candidate_payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {result["tool_name"]: result for result in candidate_payload["tool_results"]}


def _score(tool: dict[str, Any] | None, key: str) -> float | None:
    if not tool:
        return None
    value = tool.get("scores", {}).get(key)
    if value is None:
        return None
    return float(value)


def _head_state(esmc: dict[str, Any] | None, head: str) -> str | None:
    if not esmc:
        return None
    value = (
        esmc.get("evidence", {})
        .get("task_heads", {})
        .get(head, {})
        .get("prediction", {})
        .get("state")
    )
    return None if value is None else str(value)


def load_run(run_dir: Path, dataset: str) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    manifest = _read_json(run_dir / "manifest.json")
    selection = _read_json(run_dir / "selection.json")
    selected_by_id = {
        item["candidate_id"]: int(item["pareto_rank"])
        for item in selection.get("selected", [])
    }
    rows: list[dict[str, Any]] = []
    for path in sorted((run_dir / "candidates").glob("*.json")):
        payload = _read_json(path)
        candidate = payload["candidate"]
        sequence = str(candidate["sequence"]).upper()
        tools = _tool_map(payload)
        rp3 = tools.get("rp3net")
        tnp = tools.get("therapeutic_nanobody_profiler")
        abnativ = tools.get("abnativ2")
        esmc = tools.get("esmc_sequence_risk")
        rows.append(
            {
                "dataset": dataset,
                "candidate_id": str(candidate["candidate_id"]),
                "sequence_sha256": hashlib.sha256(sequence.encode("utf-8")).hexdigest(),
                "_sequence": sequence,
                "workflow_decision": str(payload["decision"]),
                "selected_by_active_workflow": str(candidate["candidate_id"]) in selected_by_id,
                "active_pareto_rank": selected_by_id.get(str(candidate["candidate_id"])),
                "sequence_qc_status": tools.get("sequence_qc", {}).get("status"),
                "rp3_status": None if not rp3 else rp3.get("status"),
                "tnp_status": None if not tnp else tnp.get("status"),
                "abnativ_status": None if not abnativ else abnativ.get("status"),
                "esmc_status": None if not esmc else esmc.get("status"),
                "rp3_expression_probability": _score(rp3, "expression_probability"),
                "tnp_developability_risk_count": _score(tnp, "developability_risk_count"),
                "tnp_red_flag_count": _score(tnp, "red_flag_count"),
                "tnp_amber_flag_count": _score(tnp, "amber_flag_count"),
                "abnativ_vh2_nativeness": _score(abnativ, "vh2_nativeness"),
                "abnativ_vhh2_nativeness": _score(abnativ, "vhh2_nativeness"),
                "esmc_pll_per_residue": _score(esmc, "pll_per_residue"),
                "esmc_vhh_plausibility_percentile": _score(esmc, "vhh_plausibility_percentile"),
                "esmc_embedding_ood_risk": _score(esmc, "vhh_embedding_ood_risk"),
                "esmc_low_likelihood_residue_fraction": _score(esmc, "low_likelihood_residue_fraction"),
                "esmc_predicted_apparent_tm_c": _score(esmc, "predicted_apparent_tm_c"),
                "esmc_predicted_apparent_tm_pi90_low_c": _score(esmc, "predicted_apparent_tm_pi90_low_c"),
                "esmc_predicted_apparent_tm_pi90_high_c": _score(esmc, "predicted_apparent_tm_pi90_high_c"),
                "esmc_vhh_source_domain_probability": _score(esmc, "vhh_source_domain_probability"),
                "esmc_source_domain_state": _head_state(esmc, "source_domain"),
                "esmc_expression_transfer_probability": _score(
                    esmc, "general_protein_ecoli_expression_transfer_probability"
                ),
                "esmc_expression_transfer_state": _head_state(esmc, "expression_transfer"),
                "esmc_tm_state": _head_state(esmc, "thermostability"),
            }
        )
    if len(rows) != int(manifest["candidate_count"]):
        raise ValueError(
            f"Candidate trace count mismatch for {dataset}: {len(rows)} != "
            f"{manifest['candidate_count']}"
        )
    meta = {
        "dataset": dataset,
        "run_id": manifest["run_id"],
        "candidate_count": manifest["candidate_count"],
        "duration_seconds": manifest["duration_seconds"],
        "input_path": manifest["input"]["path"],
        "input_sha256": manifest["input"]["sha256"],
        "config_path": manifest["input"]["config"]["path"],
        "config_sha256": manifest["input"]["config"]["sha256"],
        "prepare_errors": manifest.get("prepare_errors", {}),
        "active_objectives": selection.get("active_objectives", []),
        "selected_count": len(selection.get("selected", [])),
        "esmc_absent_from_formal_objectives": not any(
            "esmc" in value.lower() for value in selection.get("active_objectives", [])
        ),
    }
    return rows, meta


def _rankdata(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        average_rank = (start + end - 1) / 2.0 + 1.0
        for position in order[start:end]:
            ranks[position] = average_rank
        start = end
    return ranks


def _pearson(x: list[float], y: list[float]) -> float | None:
    if len(x) < 3:
        return None
    mean_x = sum(x) / len(x)
    mean_y = sum(y) / len(y)
    numerator = sum((a - mean_x) * (b - mean_y) for a, b in zip(x, y))
    denominator = math.sqrt(
        sum((a - mean_x) ** 2 for a in x) * sum((b - mean_y) ** 2 for b in y)
    )
    return None if denominator == 0 else numerator / denominator


def correlations(rows: list[dict[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for name, old_key, new_key, old_direction, new_direction in CORRELATION_SPECS:
        pairs = [
            (float(row[old_key]), float(row[new_key]))
            for row in rows
            if row.get(old_key) is not None and row.get(new_key) is not None
        ]
        x = [pair[0] for pair in pairs]
        y = [pair[1] for pair in pairs]
        result[name] = {
            "n_complete_pairs": len(pairs),
            "old_field": old_key,
            "new_field": new_key,
            "old_direction": old_direction,
            "new_direction": new_direction,
            "pearson_r": _pearson(x, y),
            "spearman_rho": _pearson(_rankdata(x), _rankdata(y)) if pairs else None,
            "interpretation_warning": (
                "Association is model-behaviour evidence, not accuracy evidence; "
                "PVRIG candidate property ground truth is missing."
            ),
        }
    return result


def _percentile_ranks(values: list[float], direction: str) -> list[float]:
    transformed = values if direction == "maximize" else [-value for value in values]
    ranks = _rankdata(transformed)
    denominator = max(1, len(values) - 1)
    return [(rank - 1.0) / denominator for rank in ranks]


def disagreement_rows(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    output: list[dict[str, Any]] = []
    for pair_name, old_key, new_key, old_direction, new_direction in PAIR_SPECS:
        complete = [
            row
            for row in rows
            if row.get(old_key) is not None and row.get(new_key) is not None
        ]
        old_ranks = _percentile_ranks(
            [float(row[old_key]) for row in complete], old_direction
        )
        new_ranks = _percentile_ranks(
            [float(row[new_key]) for row in complete], new_direction
        )
        pair_rows: list[dict[str, Any]] = []
        for row, old_rank, new_rank in zip(complete, old_ranks, new_ranks):
            pair_rows.append(
                {
                    "dataset": row["dataset"],
                    "candidate_id": row["candidate_id"],
                    "sequence_sha256": row["sequence_sha256"],
                    "pair": pair_name,
                    "old_score": row[old_key],
                    "new_score": row[new_key],
                    "old_favourability_percentile": old_rank,
                    "new_favourability_percentile": new_rank,
                    "absolute_rank_gap": abs(old_rank - new_rank),
                    "large_disagreement_ge_0_5": abs(old_rank - new_rank) >= 0.5,
                    "selected_by_active_workflow": row["selected_by_active_workflow"],
                    "workflow_decision": row["workflow_decision"],
                    "esmc_source_domain_state": row["esmc_source_domain_state"],
                    "esmc_expression_transfer_state": row["esmc_expression_transfer_state"],
                }
            )
        output.extend(sorted(pair_rows, key=lambda item: item["absolute_rank_gap"], reverse=True))
    return output


def _dominates(a: list[float], b: list[float]) -> bool:
    return all(x >= y for x, y in zip(a, b)) and any(x > y for x, y in zip(a, b))


def first_pareto_front(
    rows: list[dict[str, Any]],
    objectives: list[tuple[str, str]],
) -> list[dict[str, Any]]:
    complete = [
        row for row in rows if all(row.get(field) is not None for field, _ in objectives)
    ]
    vectors = []
    for row in complete:
        vector = [
            float(row[field]) if direction == "maximize" else -float(row[field])
            for field, direction in objectives
        ]
        vectors.append(vector)
    front = []
    for index, row in enumerate(complete):
        if not any(
            _dominates(vectors[other], vectors[index])
            for other in range(len(complete))
            if other != index
        ):
            front.append(row)
    return front


def _levenshtein(a: str, b: str) -> int:
    if len(a) < len(b):
        a, b = b, a
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        current = [i]
        for j, char_b in enumerate(b, start=1):
            current.append(
                min(
                    current[-1] + 1,
                    previous[j] + 1,
                    previous[j - 1] + (char_a != char_b),
                )
            )
        previous = current
    return previous[-1]


def diversity(rows: Iterable[dict[str, Any]]) -> dict[str, Any]:
    sequences = [str(row["_sequence"]) for row in rows]
    distances = [
        _levenshtein(sequences[i], sequences[j]) / max(len(sequences[i]), len(sequences[j]))
        for i in range(len(sequences))
        for j in range(i + 1, len(sequences))
    ]
    return {
        "candidate_count": len(sequences),
        "pair_count": len(distances),
        "minimum_normalized_edit_distance": min(distances) if distances else None,
        "median_normalized_edit_distance": median(distances) if distances else None,
    }


def counterfactual(
    rows: list[dict[str, Any]], include_candidate_ids: bool = False
) -> dict[str, Any]:
    old_objectives = [
        ("rp3_expression_probability", "maximize"),
        ("tnp_developability_risk_count", "minimize"),
        ("abnativ_vh2_nativeness", "maximize"),
        ("abnativ_vhh2_nativeness", "maximize"),
    ]
    esmc_objectives = [
        ("esmc_expression_transfer_probability", "maximize"),
        ("esmc_predicted_apparent_tm_c", "maximize"),
        ("esmc_vhh_source_domain_probability", "maximize"),
    ]
    old_front = first_pareto_front(rows, old_objectives)
    esmc_front = first_pareto_front(rows, esmc_objectives)
    old_ids = {row["candidate_id"] for row in old_front}
    esmc_ids = {row["candidate_id"] for row in esmc_front}
    union = old_ids | esmc_ids
    result = {
        "old_active_first_front_count": len(old_front),
        "exploratory_esmc_first_front_count": len(esmc_front),
        "front_overlap_count": len(old_ids & esmc_ids),
        "front_jaccard": len(old_ids & esmc_ids) / len(union) if union else None,
        "old_active_first_front_diversity": diversity(old_front),
        "exploratory_esmc_first_front_diversity": diversity(esmc_front),
        "warning": (
            "The ESM-C front is deliberately exploratory and must not be used for "
            "switching: its expression and Tm heads do not meet replacement gates, "
            "and source-domain probability is not humanness or immunogenicity."
        ),
    }
    if include_candidate_ids:
        result["exploratory_esmc_first_front_ids"] = sorted(esmc_ids)
    return result


def _quantile(values: list[float], probability: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    position = probability * (len(ordered) - 1)
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    weight = position - lower
    return ordered[lower] * (1 - weight) + ordered[upper] * weight


def summarize(rows: list[dict[str, Any]], meta: dict[str, Any]) -> dict[str, Any]:
    fields = [
        "rp3_expression_probability",
        "tnp_developability_risk_count",
        "abnativ_vh2_nativeness",
        "abnativ_vhh2_nativeness",
        "esmc_pll_per_residue",
        "esmc_embedding_ood_risk",
        "esmc_predicted_apparent_tm_c",
        "esmc_vhh_source_domain_probability",
        "esmc_expression_transfer_probability",
    ]
    distributions = {}
    for field in fields:
        values = [float(row[field]) for row in rows if row.get(field) is not None]
        distributions[field] = {
            "n": len(values),
            "minimum": min(values) if values else None,
            "q25": _quantile(values, 0.25),
            "median": _quantile(values, 0.5),
            "q75": _quantile(values, 0.75),
            "maximum": max(values) if values else None,
        }
    status_fields = [
        "sequence_qc_status",
        "rp3_status",
        "tnp_status",
        "abnativ_status",
        "esmc_status",
        "workflow_decision",
        "esmc_source_domain_state",
        "esmc_expression_transfer_state",
        "esmc_tm_state",
    ]
    status_counts = {
        field: dict(sorted(Counter(str(row.get(field)) for row in rows).items()))
        for field in status_fields
    }
    complete_old = sum(
        all(
            row.get(field) is not None
            for field in (
                "rp3_expression_probability",
                "tnp_developability_risk_count",
                "abnativ_vh2_nativeness",
                "abnativ_vhh2_nativeness",
            )
        )
        for row in rows
    )
    selected_rows = [row for row in rows if row["selected_by_active_workflow"]]
    return {
        "run": meta,
        "complete_old_model_score_count": complete_old,
        "complete_old_model_score_fraction": complete_old / len(rows),
        "status_counts": status_counts,
        "score_distributions": distributions,
        "active_selected_diversity": diversity(selected_rows),
        "large_disagreement_counts": dict(
            Counter(
                item["pair"]
                for item in disagreement_rows(rows)
                if item["large_disagreement_ge_0_5"]
            )
        ),
        "ground_truth_status": {
            "binding_negative_vhh": "missing",
            "vhh_expression_measurements": "missing",
            "vhh_apparent_tm_measurements": "missing",
            "clinical_immunogenicity_labels": "missing",
            "consequence": (
                "No candidate-level accuracy, hit-rate improvement, or false-negative "
                "reduction claim can be made from this run."
            ),
        },
    }


def _write_rows(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--public-run", required=True, type=Path)
    parser.add_argument("--private-run", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    public_rows, public_meta = load_run(args.public_run.resolve(), "public_patent_PVRIG")
    private_rows, private_meta = load_run(args.private_run.resolve(), "private_project_PVRIG")
    output_fields = [key for key in public_rows[0] if not key.startswith("_")]
    _write_rows(args.output / "public_candidate_comparison.csv", public_rows, output_fields)
    _write_rows(args.output / "private_candidate_comparison.csv", private_rows, output_fields)
    disagreement_fields = [
        "dataset",
        "candidate_id",
        "sequence_sha256",
        "pair",
        "old_score",
        "new_score",
        "old_favourability_percentile",
        "new_favourability_percentile",
        "absolute_rank_gap",
        "large_disagreement_ge_0_5",
        "selected_by_active_workflow",
        "workflow_decision",
        "esmc_source_domain_state",
        "esmc_expression_transfer_state",
    ]
    _write_rows(
        args.output / "public_disagreements.csv",
        disagreement_rows(public_rows),
        disagreement_fields,
    )
    _write_rows(
        args.output / "private_disagreements.csv",
        disagreement_rows(private_rows),
        disagreement_fields,
    )
    analysis = {
        "schema_version": 1,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "public": summarize(public_rows, public_meta),
        "private": summarize(private_rows, private_meta),
        "correlations": {
            "public": correlations(public_rows),
            "private": correlations(private_rows),
        },
        "pareto_counterfactual": {
            "public": counterfactual(public_rows, include_candidate_ids=True),
            "private": counterfactual(private_rows, include_candidate_ids=False),
        },
        "formal_shadow_invariance": {
            "public_esmc_absent_from_formal_objectives": public_meta[
                "esmc_absent_from_formal_objectives"
            ],
            "private_esmc_absent_from_formal_objectives": private_meta[
                "esmc_absent_from_formal_objectives"
            ],
            "verified_by_trace": (
                public_meta["esmc_absent_from_formal_objectives"]
                and private_meta["esmc_absent_from_formal_objectives"]
            ),
            "meaning": (
                "ESM-C shadow status/scores cannot alter the formal Pareto objectives "
                "or fail-fast decision in these runs."
            ),
        },
    }
    _write_json(args.output / "unified_analysis.json", analysis)
    generated = sorted(
        path
        for path in args.output.glob("*")
        if path.is_file() and path.name != "manifest.json"
    )
    manifest = {
        "schema_version": 1,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "privacy": {
            "amino_acid_sequences_written": False,
            "private_candidate_ids_and_scores_present": True,
            "handling": "Level 2 Sensitive; do not publish without review/redaction.",
        },
        "source_runs": [
            {
                "dataset": "public_patent_PVRIG",
                "path": str(args.public_run.resolve()),
                "manifest_sha256": _sha256(args.public_run.resolve() / "manifest.json"),
            },
            {
                "dataset": "private_project_PVRIG",
                "path": str(args.private_run.resolve()),
                "manifest_sha256": _sha256(args.private_run.resolve() / "manifest.json"),
            },
        ],
        "files": [
            {"name": path.name, "bytes": path.stat().st_size, "sha256": _sha256(path)}
            for path in generated
        ],
    }
    _write_json(args.output / "manifest.json", manifest)
    print(json.dumps({"output": str(args.output.resolve()), "files": len(generated) + 1}))


if __name__ == "__main__":
    main()
