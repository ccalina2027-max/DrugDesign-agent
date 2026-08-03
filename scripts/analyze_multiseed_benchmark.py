from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import Any


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def tool_map(candidate_payload: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {
        item["tool_name"]: item
        for item in candidate_payload.get("tool_results", [])
    }


def selection_route_map(selection: dict[str, Any]) -> dict[str, str]:
    routes: dict[str, str] = {}
    for item in selection.get("selected", []):
        routes[item["candidate_id"]] = "selected"
    for item in selection.get("review_only", []):
        routes[item["candidate_id"]] = "review_only"
    for item in selection.get("rejected", []):
        routes.setdefault(item["candidate_id"], "rejected")
    return routes


def write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compare the multiseed/template/CDR run with the prior run."
    )
    parser.add_argument("--new-run", required=True)
    parser.add_argument("--old-run", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    new_run = Path(args.new_run).resolve()
    old_run = Path(args.old_run).resolve()
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    new_selection_path = new_run / "selection.json"
    old_selection_path = old_run / "selection.json"
    new_selection = load_json(new_selection_path)
    old_selection = load_json(old_selection_path)
    old_routes = selection_route_map(old_selection)
    old_candidates = {
        path.stem: load_json(path)
        for path in (old_run / "candidates").glob("*.json")
    }

    all_rows: list[dict[str, Any]] = []
    tool_status_counts: Counter[tuple[str, str]] = Counter()
    flag_counts: Counter[tuple[str, str]] = Counter()
    route_counts: Counter[str] = Counter()
    successful_ensemble_counts: Counter[int] = Counter()
    for rank_item in new_selection.get("full_ranking", []):
        candidate_id = rank_item["candidate_id"]
        new_payload = load_json(new_run / "candidates" / f"{candidate_id}.json")
        new_tools = tool_map(new_payload)
        old_payload = old_candidates.get(candidate_id, {})
        old_tools = tool_map(old_payload)
        for tool_name, result in new_tools.items():
            tool_status_counts[(tool_name, str(result.get("status")))] += 1
            for flag in result.get("flags", []):
                flag_counts[(tool_name, str(flag))] += 1
        route_counts[str(rank_item.get("route"))] += 1

        boltz = new_tools.get("boltz2", {})
        boltz_scores = boltz.get("scores", {})
        ensemble = boltz.get("evidence", {}).get("ensemble", {})
        old_boltz = old_tools.get("boltz2", {})
        old_boltz_scores = old_boltz.get("scores", {})
        nanobind = new_tools.get("nanobind", {})
        tnp = new_tools.get("therapeutic_nanobody_profiler", {})
        abnativ2 = new_tools.get("abnativ2", {})
        esmc = new_tools.get("esmc_sequence_risk", {})
        successful = int(
            boltz_scores.get("ensemble_successful_sample_count", 0)
        )
        successful_ensemble_counts[successful] += 1
        differences = rank_item.get(
            "imgt_cdr_differences_to_nearest_selected"
        ) or {}
        all_rows.append(
            {
                "global_rank": rank_item.get("global_rank"),
                "candidate_id": candidate_id,
                "final_status": rank_item.get("final_status"),
                "route": rank_item.get("route"),
                "boundary_marker": rank_item.get("boundary_marker"),
                "priority_rank_vector": json.dumps(
                    rank_item.get("priority_rank_vector", []),
                    ensure_ascii=False,
                ),
                "sequence": rank_item.get("sequence"),
                "CDR1": rank_item.get("CDR1"),
                "CDR2": rank_item.get("CDR2"),
                "CDR3": rank_item.get("CDR3"),
                "nearest_selected_candidate_id": rank_item.get(
                    "nearest_selected_candidate_id"
                ),
                "D_CDR1": differences.get("CDR1"),
                "D_CDR2": differences.get("CDR2"),
                "D_CDR3": differences.get("CDR3"),
                "D_CDR_total": differences.get("total"),
                "new_boltz_status": boltz.get("status"),
                "new_boltz_ensemble_state": ensemble.get("state"),
                "ensemble_successful_samples": successful,
                "ensemble_seed_coverage": boltz_scores.get(
                    "ensemble_seed_coverage"
                ),
                "deep_reviewed": boltz.get("evidence", {}).get(
                    "deep_reviewed"
                ),
                "iptm_median": boltz_scores.get("iptm_median"),
                "iptm_iqr": boltz_scores.get("iptm_iqr"),
                "confidence_score_median": boltz_scores.get(
                    "confidence_score_median"
                ),
                "dominant_pose_cluster_fraction": boltz_scores.get(
                    "dominant_pose_cluster_fraction"
                ),
                "intended_interface_support_fraction": boltz_scores.get(
                    "intended_interface_support_fraction"
                ),
                "blocking_interface_coverage_median": boltz_scores.get(
                    "blocking_interface_coverage_median"
                ),
                "pvrl2_steric_overlap_fraction_median": boltz_scores.get(
                    "pvrl2_steric_overlap_vhh_residue_fraction_median"
                ),
                "nanobind_affinity_upper_molar": nanobind.get(
                    "scores", {}
                ).get("affinity_upper_molar"),
                "tnp_risk_count": tnp.get("scores", {}).get(
                    "developability_risk_count"
                ),
                "esmc_embedding_ood_percentile": esmc.get("scores", {}).get(
                    "embedding_ood_percentile"
                ),
                "abnativ2_vh2_nativeness": abnativ2.get("scores", {}).get(
                    "vh2_nativeness"
                ),
                "abnativ2_vhh2_nativeness": abnativ2.get(
                    "scores", {}
                ).get("vhh2_nativeness"),
                "new_boltz_flags": "|".join(boltz.get("flags", [])),
                "new_selection_reasons": json.dumps(
                    rank_item.get("reasons", []), ensure_ascii=False
                ),
                "old_route": old_routes.get(candidate_id, "unknown"),
                "old_boltz_status": old_boltz.get("status"),
                "old_single_iptm": old_boltz_scores.get("iptm"),
                "old_blocking_state": old_boltz.get(
                    "evidence", {}
                ).get("blocking_proxy", {}).get("state"),
                "old_boltz_flags": "|".join(old_boltz.get("flags", [])),
                "comparison_warning": (
                    "old_single_iptm_vs_new_ensemble_median_not_identical_inputs"
                ),
            }
        )

    all_fields = list(all_rows[0]) if all_rows else []
    write_csv(output / "all_candidates_comparison.csv", all_rows, all_fields)
    write_csv(
        output / "tool_status_counts.csv",
        [
            {"tool": tool, "status": status, "count": count}
            for (tool, status), count in sorted(tool_status_counts.items())
        ],
        ["tool", "status", "count"],
    )
    write_csv(
        output / "flag_counts.csv",
        [
            {"tool": tool, "flag": flag, "count": count}
            for (tool, flag), count in sorted(flag_counts.items())
        ],
        ["tool", "flag", "count"],
    )
    write_csv(
        output / "route_counts.csv",
        [
            {"route": route, "count": count}
            for route, count in sorted(route_counts.items())
        ],
        ["route", "count"],
    )
    sensitivity = new_selection.get("cdr_threshold_sensitivity", [])
    write_csv(
        output / "cdr_threshold_sensitivity.csv",
        sensitivity,
        [
            "minimum_imgt_cdr_residue_differences",
            "selected_count",
        ],
    )
    summary = {
        "new_candidate_count": len(all_rows),
        "new_pass_count": new_selection.get("pass_count"),
        "pass_boundary_after_global_rank": new_selection.get(
            "pass_boundary_after_global_rank"
        ),
        "new_route_counts": dict(route_counts),
        "old_route_counts": dict(Counter(old_routes.values())),
        "ensemble_successful_sample_count_distribution": {
            str(key): value
            for key, value in sorted(successful_ensemble_counts.items())
        },
        "cdr_threshold_sensitivity": sensitivity,
        "claim_limit": (
            "This comparison is descriptive. The old single-structure score and "
            "new target-template ensemble median are not identical endpoints, "
            "and no accuracy conclusion is possible without real labels."
        ),
    }
    (output / "funnel_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    manifest = {
        "new_run": str(new_run),
        "old_run": str(old_run),
        "new_selection_sha256": sha256_file(new_selection_path),
        "old_selection_sha256": sha256_file(old_selection_path),
        "script_path": str(Path(__file__).resolve()),
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "outputs": {
            path.name: sha256_file(path)
            for path in sorted(output.iterdir())
            if path.is_file()
        },
    }
    (output / "analysis_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
