from __future__ import annotations

import copy
import csv
import hashlib
import json
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from drug_agent_vhh.config import load_config
from drug_agent_vhh.models import (
    Candidate,
    CandidateAssessment,
    TaskContext,
    ToolResult,
    ToolStatus,
    WorkflowRun,
)
from drug_agent_vhh.reporting import write_reports
from drug_agent_vhh.runners.blocking_proxy import evaluate_blocking_proxy
from drug_agent_vhh.selection import select_candidates, write_selection_report
from drug_agent_vhh.tracking import RunStore, write_json
from drug_agent_vhh.workflow import aggregate_decision


PROJECT = Path(
    "/vepfs-mlp2/queue010/20262203012/PULSE_project/"
    "DrugDesign-agent-vhh"
)
INPUT_FASTA = (
    PROJECT
    / "data/processed/bench_mark_blind_20260801/bench_mark_blind_334.fasta"
)
BASELINE_RUN = (
    PROJECT / "runs/bench_mark_blind_20260801/merged/merged_run.json"
)
CURRENT_CONFIG = PROJECT / "config/default.json"
RUN_ROOT = PROJECT / "runs/bench_mark_blind_current_funnel_20260802"
RESULT_OVERRIDE_FILES = [
    RUN_ROOT
    / "retries/tnp/20260802T095638Z-4aab65e4/"
    "candidates/BMK2-0150.json"
]

CURRENT_TOOL_ORDER = [
    "sequence_qc",
    "anarcii",
    "esmc_sequence_risk",
    "therapeutic_nanobody_profiler",
    "abnativ2",
    "netmhciipan43",
    "boltz2",
    "nanobind",
]
REUSED_MODEL_KEYS = [
    "anarcii",
    "tnp",
    "abnativ2",
    "netmhciipan43",
    "nanobind",
]
ESMC_BASE_SCORE_KEYS = [
    "pll_per_residue",
    "minimum_residue_log_probability",
    "vhh_plausibility_percentile",
    "vhh_embedding_ood_risk",
    "low_likelihood_residue_fraction",
]


def now() -> str:
    return datetime.now(UTC).isoformat()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def result_from_dict(value: dict[str, Any]) -> ToolResult:
    return ToolResult(
        tool_name=str(value["tool_name"]),
        tool_version=str(value["tool_version"]),
        stage=str(value["stage"]),
        status=ToolStatus(str(value["status"])),
        decision_role=str(value.get("decision_role", "active")),
        scores=dict(value.get("scores", {})),
        flags=[str(item) for item in value.get("flags", [])],
        evidence=copy.deepcopy(value.get("evidence", {})),
        artifacts=[str(item) for item in value.get("artifacts", [])],
        message=str(value.get("message", "")),
        duration_seconds=float(value.get("duration_seconds", 0.0)),
    )

def load_result_overrides() -> dict[tuple[str, str], ToolResult]:
    overrides: dict[tuple[str, str], ToolResult] = {}
    for path in RESULT_OVERRIDE_FILES:
        raw = json.loads(path.read_text(encoding="utf-8"))
        candidate_id = str(raw["candidate"]["candidate_id"])
        for value in raw["tool_results"]:
            if value["tool_name"] == "sequence_qc":
                continue
            key = (candidate_id, str(value["tool_name"]))
            if key in overrides:
                raise ValueError(f"Duplicate result override: {key}")
            result = result_from_dict(value)
            result.evidence["iteration_reuse"] = {
                "mode": "single_candidate_mechanical_retry",
                "source_candidate_json": str(path),
                "reason": (
                    "The previous batch mapping omitted this result; the "
                    "same configured model was rerun before score freeze."
                ),
            }
            overrides[key] = result
    return overrides


def verify_reuse_contract(
    old_config: dict[str, Any],
    current: dict[str, Any],
) -> dict[str, Any]:
    checks: dict[str, Any] = {}
    for key in REUSED_MODEL_KEYS:
        old = old_config["models"][key]
        new = current["models"][key]
        fields = ["version", "parameters", "thresholds", "paths"]
        comparison = {field: old.get(field) == new.get(field) for field in fields}
        if not all(comparison.values()):
            raise ValueError(f"Unsafe reuse for {key}: {comparison}")
        checks[key] = comparison

    old_boltz = old_config["models"]["boltz2"]
    new_boltz = current["models"]["boltz2"]
    inference_keys = [
        "model",
        "recycling_steps",
        "diffusion_samples",
        "sampling_steps",
        "seed",
        "no_kernels",
        "msa_mode",
    ]
    parameter_checks = {
        key: old_boltz["parameters"].get(key)
        == new_boltz["parameters"].get(key)
        for key in inference_keys
    }
    boltz_checks = {
        "version": old_boltz.get("version") == new_boltz.get("version"),
        "target_fasta": old_boltz["paths"].get("target_fasta")
        == new_boltz["paths"].get("target_fasta"),
        "inference_parameters": all(parameter_checks.values()),
        "old_inference_parameters": {
            key: old_boltz["parameters"].get(key) for key in inference_keys
        },
        "new_inference_parameters": {
            key: new_boltz["parameters"].get(key) for key in inference_keys
        },
    }
    if not all(
        boltz_checks[key]
        for key in ("version", "target_fasta", "inference_parameters")
    ):
        raise ValueError(f"Unsafe Boltz structure reuse: {boltz_checks}")
    checks["boltz2"] = boltz_checks

    old_esmc = old_config["models"]["esmc_sequence_risk"]
    new_esmc = current["models"]["esmc_sequence_risk"]
    mathematical_keys = [
        "device",
        "dtype",
        "layer",
        "pooling",
        "pll_mode",
        "pll_batch_size",
        "anomaly_top_k",
        "use_flash_attn",
    ]
    esmc_checks = {
        "version": old_esmc.get("version") == new_esmc.get("version"),
        "base_parameters": all(
            old_esmc["parameters"].get(key) == new_esmc["parameters"].get(key)
            for key in mathematical_keys
        ),
        "checkpoint": old_esmc["paths"].get("checkpoint")
        == new_esmc["paths"].get("checkpoint"),
        "reference_artifact": old_esmc["paths"].get("reference_artifact")
        == new_esmc["paths"].get("reference_artifact"),
        "reference_manifest": old_esmc["paths"].get("reference_manifest")
        == new_esmc["paths"].get("reference_manifest"),
        "custom_task_heads_removed": (
            "task_heads" in old_esmc["paths"]
            and "task_heads" not in new_esmc["paths"]
        ),
        "old_decision_role": old_esmc.get("decision_role", "active"),
        "new_decision_role": new_esmc.get("decision_role", "active"),
    }
    required = [
        "version",
        "base_parameters",
        "checkpoint",
        "reference_artifact",
        "reference_manifest",
        "custom_task_heads_removed",
    ]
    if not all(esmc_checks[key] for key in required):
        raise ValueError(f"Unsafe ESM-C base-score reuse: {esmc_checks}")
    checks["esmc_sequence_risk"] = esmc_checks
    checks["rp3net"] = {
        "old_enabled": old_config["models"]["rp3net"]["enabled"],
        "new_enabled": current["models"]["rp3net"]["enabled"],
        "excluded_from_current_results": True,
    }
    return checks

def rebuild_esmc(old: ToolResult) -> ToolResult:
    missing = [key for key in ESMC_BASE_SCORE_KEYS if key not in old.scores]
    if missing:
        raise ValueError(f"Old ESM-C result lacks base scores: {missing}")
    scores = {key: old.scores[key] for key in ESMC_BASE_SCORE_KEYS}
    flags: list[str] = []
    if float(scores["vhh_embedding_ood_risk"]) >= 99.0:
        flags.append("high_embedding_ood_risk_empirical_99pct")
    evidence = copy.deepcopy(old.evidence)
    evidence.pop("task_heads", None)
    batch_evidence = evidence.get("batch_evidence")
    if isinstance(batch_evidence, dict):
        batch_evidence["task_heads"] = {}
    evidence["iteration_reuse"] = {
        "mode": "frozen_base_scores_reclassified_without_custom_task_heads",
        "reason": (
            "Checkpoint, mathematical parameters, cached artifacts, and "
            "empirical VHH reference are unchanged."
        ),
        "source_result_status": old.status.value,
        "source_decision_role": old.decision_role,
    }
    evidence["output_semantics"] = (
        "ESM-C sequence plausibility and empirical natural-VHH OOD evidence; "
        "not PVRIG binding, expression, affinity, or immunogenicity."
    )
    return ToolResult(
        tool_name=old.tool_name,
        tool_version=old.tool_version,
        stage=old.stage,
        status=ToolStatus.WARNING if flags else ToolStatus.PASS,
        decision_role="active",
        scores=scores,
        flags=flags,
        evidence=evidence,
        artifacts=list(old.artifacts),
        message=(
            "Frozen ESM-C base evidence was reclassified under the current "
            "configuration with custom transfer heads removed."
        ),
        duration_seconds=0.0,
    )


def rebuild_boltz(
    old: ToolResult,
    model: dict[str, Any],
) -> ToolResult:
    scores = {
        key: old.scores[key]
        for key in ("confidence_score", "complex_plddt", "iptm", "ptm")
        if key in old.scores
    }
    thresholds = model["thresholds"]
    flags: list[str] = []
    primary = scores.get("confidence_score", scores.get("iptm"))
    if primary is None:
        raise ValueError("Old Boltz result has no complex confidence score.")
    if float(primary) < float(
        thresholds.get("complex_confidence_warning", 0.5)
    ):
        flags.append("low_complex_confidence")
    iptm = scores.get("iptm")
    if iptm is None:
        flags.append("interface_iptm_unavailable")
    elif float(iptm) < float(
        thresholds.get("interface_iptm_warning", 0.5)
    ):
        flags.append("low_interface_iptm")

    confidence_path = Path(str(old.evidence["confidence_json"]))
    structures = sorted(confidence_path.parent.glob("*model_0.cif"))
    if len(structures) != 1:
        raise FileNotFoundError(
            f"Expected one mmCIF beside {confidence_path}, found {len(structures)}"
        )
    reference_pdb = Path(model["paths"]["blocking_reference_pdb"])
    interface_csv = Path(model["paths"]["blocking_interface_csv"])
    blocking_scores, blocking_evidence, blocking_flags = evaluate_blocking_proxy(
        prediction_cif=structures[0],
        reference_pdb=reference_pdb,
        interface_csv=interface_csv,
        thresholds=thresholds,
        binding_iptm=float(iptm) if iptm is not None else None,
        target_uniprot_start=int(
            model["parameters"].get("target_uniprot_start", 41)
        ),
    )
    scores.update(blocking_scores)
    flags.extend(flag for flag in blocking_flags if flag not in flags)
    evidence = copy.deepcopy(old.evidence)
    evidence["blocking_proxy"] = blocking_evidence
    evidence["blocking_reference_pdb"] = str(reference_pdb.resolve())
    evidence["blocking_interface_csv"] = str(interface_csv.resolve())
    evidence["iteration_reuse"] = {
        "mode": "frozen_mmcif_with_current_deterministic_blocking_proxy",
        "reason": (
            "Boltz-2 version, target, inference parameters, and seed are "
            "unchanged; only deterministic 9E6Y post-processing was added."
        ),
        "source_confidence_json": str(confidence_path),
        "source_prediction_cif": str(structures[0]),
    }
    evidence["disclaimer"] = (
        "Complex confidence and the uncalibrated structural competition "
        "proxy do not prove PVRIG binding or PVRIG-PVRL2 blockade."
    )
    artifacts = list(old.artifacts)
    if str(structures[0]) not in artifacts:
        artifacts.append(str(structures[0]))
    return ToolResult(
        tool_name=old.tool_name,
        tool_version=old.tool_version,
        stage=old.stage,
        status=ToolStatus.WARNING if flags else ToolStatus.PASS,
        decision_role="active",
        scores=scores,
        flags=flags,
        evidence=evidence,
        artifacts=artifacts,
        message=(
            "Frozen Boltz-2 structure/confidence plus the current blocking "
            "proxy were evaluated."
        ),
        duration_seconds=0.0,
    )

def main() -> int:
    current = load_config(CURRENT_CONFIG)
    baseline = json.loads(BASELINE_RUN.read_text(encoding="utf-8"))
    old_config = baseline["context"]["config"]
    reuse_checks = verify_reuse_contract(old_config, current)
    result_overrides = load_result_overrides()

    raw_assessments = baseline["assessments"]
    if len(raw_assessments) != 334:
        raise ValueError(
            f"Expected 334 baseline assessments, found {len(raw_assessments)}"
        )
    assessments: list[CandidateAssessment] = []
    proxy_states: Counter[str] = Counter()
    proxy_errors: list[dict[str, str]] = []

    for raw in raw_assessments:
        candidate_value = raw["candidate"]
        candidate = Candidate(
            candidate_id=str(candidate_value["candidate_id"]),
            sequence=str(candidate_value["sequence"]).upper(),
            description=str(candidate_value.get("description", "")),
            metadata=copy.deepcopy(candidate_value.get("metadata", {})),
        )
        old_results = {
            item["tool_name"]: result_from_dict(item)
            for item in raw["tool_results"]
        }
        results: list[ToolResult] = []
        for tool_name in CURRENT_TOOL_ORDER:
            if tool_name == "esmc_sequence_risk":
                result = rebuild_esmc(old_results[tool_name])
            elif tool_name == "boltz2":
                try:
                    result = rebuild_boltz(
                        old_results[tool_name],
                        current["models"]["boltz2"],
                    )
                    state = str(
                        result.evidence["blocking_proxy"].get("state", "UNKNOWN")
                    )
                    proxy_states[state] += 1
                except Exception as exc:
                    proxy_errors.append(
                        {
                            "candidate_id": candidate.candidate_id,
                            "error": f"{type(exc).__name__}: {exc}",
                        }
                    )
                    result = ToolResult(
                        tool_name="boltz2",
                        tool_version=str(
                            current["models"]["boltz2"]["version"]
                        ),
                        stage="binding_confidence",
                        status=ToolStatus.ERROR,
                        scores={},
                        flags=["blocking_proxy_error"],
                        evidence={
                            "state": "ERROR",
                            "error": f"{type(exc).__name__}: {exc}",
                        },
                        message="Blocking proxy replay failed.",
                    )
            elif (candidate.candidate_id, tool_name) in result_overrides:
                result = copy.deepcopy(
                    result_overrides[(candidate.candidate_id, tool_name)]
                )
                result.decision_role = "active"
            else:
                result = old_results[tool_name]
                result.decision_role = "active"
                result.evidence["iteration_reuse"] = {
                    "mode": "exact_frozen_result",
                    "reason": (
                        "Model version, parameters, thresholds, and paths "
                        "match the previous benchmark."
                    ),
                }
            results.append(result)
        assessments.append(
            CandidateAssessment(
                candidate=candidate,
                tool_results=results,
                decision=aggregate_decision(
                    results,
                    set(current["workflow"]["hard_gate_tools"]),
                ),
            )
        )

    ids = [item.candidate.candidate_id for item in assessments]
    if len(ids) != len(set(ids)):
        raise ValueError("Candidate IDs are not unique.")
    sequence_hashes = {
        item.candidate.candidate_id: hashlib.sha256(
            item.candidate.sequence.encode("utf-8")
        ).hexdigest()
        for item in assessments
    }

    run_id = (
        datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
        + "-"
        + hashlib.sha256(
            (
                sha256_file(INPUT_FASTA)
                + sha256_file(CURRENT_CONFIG)
                + sha256_file(BASELINE_RUN)
            ).encode("ascii")
        ).hexdigest()[:8]
    )
    project = current["project"]
    context = TaskContext(
        target=project["target"],
        ligand=project["ligand"],
        intended_mechanism=project["intended_mechanism"],
        molecular_format=project["molecular_format"],
        config=current,
        run_id=run_id,
    )
    run = WorkflowRun(
        run_id=run_id,
        context=context,
        assessments=assessments,
        manifest={
            "created_at_utc": now(),
            "execution_mode": (
                "current_funnel_replay_with_verified_frozen_model_outputs"
            ),
            "candidate_count": len(assessments),
            "input_fasta": str(INPUT_FASTA),
            "input_fasta_sha256": sha256_file(INPUT_FASTA),
            "current_config": str(CURRENT_CONFIG),
            "current_config_sha256": sha256_file(CURRENT_CONFIG),
            "baseline_run": str(BASELINE_RUN),
            "baseline_run_sha256": sha256_file(BASELINE_RUN),
            "answer_key_used": False,
            "external_sequence_upload": False,
            "reuse_contract_checks": reuse_checks,
            "result_override_files": [
                str(path) for path in RESULT_OVERRIDE_FILES
            ],
            "blocking_proxy_states": dict(proxy_states),
            "blocking_proxy_errors": proxy_errors,
            "sequence_sha256_by_candidate": sequence_hashes,
        },
    )

    store = RunStore(RUN_ROOT)
    run_dir = store.save(run)
    write_reports(run, run_dir)

    all_rank_config = copy.deepcopy(current)
    all_rank_config["selection"]["max_candidates"] = len(assessments)
    all_rank_config["selection"]["minimum_sequence_distance"] = 0.0
    all_ranking = select_candidates(run, all_rank_config)
    final_selection = select_candidates(run, current)
    write_json(run_dir / "selection_all_formal.json", all_ranking)
    write_selection_report(final_selection, run_dir)

    all_rank_by_id = {
        str(item["candidate_id"]): item
        for item in all_ranking.get("selected", [])
    }
    final_selected_ids = {
        str(item["candidate_id"])
        for item in final_selection.get("selected", [])
    }
    review_by_id = {
        str(item["candidate_id"]): item
        for item in final_selection.get("review_only", [])
    }
    rejected_by_id = {
        str(item["candidate_id"]): item
        for item in final_selection.get("rejected", [])
    }

    score_keys: dict[str, list[str]] = {}
    for tool_name in CURRENT_TOOL_ORDER:
        score_keys[tool_name] = sorted(
            {
                key
                for assessment in assessments
                for result in assessment.tool_results
                if result.tool_name == tool_name
                for key in result.scores
            }
        )
    headers = [
        "blind_id",
        "sequence",
        "sequence_sha256",
        "overall_decision",
        "current_route",
        "selected_top50_diverse",
        "primary_pareto_rank",
        "priority_rank_vector",
        "tier_ranks",
        "route_reason",
    ]
    for tool_name in CURRENT_TOOL_ORDER:
        headers.extend([f"{tool_name}.status", f"{tool_name}.flags"])
        headers.extend(
            f"{tool_name}.{key}" for key in score_keys[tool_name]
        )

    with (run_dir / "current_scores.csv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        for assessment in assessments:
            candidate_id = assessment.candidate.candidate_id
            rank = all_rank_by_id.get(candidate_id, {})
            if candidate_id in final_selected_ids:
                route = "selected"
                reason: Any = ""
            elif candidate_id in review_by_id:
                route = "review_only"
                reason = review_by_id[candidate_id]
            elif candidate_id in rejected_by_id:
                route = "rejected"
                reason = rejected_by_id[candidate_id]
            else:
                route = "eligible_not_selected"
                reason = ""
            row: dict[str, Any] = {
                "blind_id": candidate_id,
                "sequence": assessment.candidate.sequence,
                "sequence_sha256": sequence_hashes[candidate_id],
                "overall_decision": assessment.decision.value,
                "current_route": route,
                "selected_top50_diverse": candidate_id in final_selected_ids,
                "primary_pareto_rank": rank.get("pareto_rank"),
                "priority_rank_vector": json.dumps(
                    rank.get("priority_rank_vector", []),
                    ensure_ascii=False,
                ),
                "tier_ranks": json.dumps(
                    rank.get("tier_ranks", {}),
                    ensure_ascii=False,
                    sort_keys=True,
                ),
                "route_reason": (
                    json.dumps(reason, ensure_ascii=False, sort_keys=True)
                    if reason
                    else ""
                ),
            }
            for result in assessment.tool_results:
                prefix = result.tool_name
                row[f"{prefix}.status"] = result.status.value
                row[f"{prefix}.flags"] = ";".join(result.flags)
                for key, value in result.scores.items():
                    row[f"{prefix}.{key}"] = value
            writer.writerow(row)

    coverage_rows: list[dict[str, Any]] = []
    for tool_name in CURRENT_TOOL_ORDER:
        values = [
            result
            for assessment in assessments
            for result in assessment.tool_results
            if result.tool_name == tool_name
        ]
        coverage_rows.append(
            {
                "tool_name": tool_name,
                "result_count": len(values),
                "expected_count": len(assessments),
                "score_bearing_count": sum(bool(item.scores) for item in values),
                "status_counts": json.dumps(
                    dict(Counter(item.status.value for item in values)),
                    sort_keys=True,
                ),
            }
        )
    with (run_dir / "model_coverage.csv").open(
        "w", encoding="utf-8-sig", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "tool_name",
                "result_count",
                "expected_count",
                "score_bearing_count",
                "status_counts",
            ],
        )
        writer.writeheader()
        writer.writerows(coverage_rows)

    route_counts = dict(
        Counter(
            "selected"
            if item.candidate.candidate_id in final_selected_ids
            else "review_only"
            if item.candidate.candidate_id in review_by_id
            else "rejected"
            if item.candidate.candidate_id in rejected_by_id
            else "eligible_not_selected"
            for item in assessments
        )
    )
    write_json(
        run_dir / "replay_summary.json",
        {
            "run_id": run_id,
            "run_directory": str(run_dir),
            "candidate_count": len(assessments),
            "answer_key_used": False,
            "external_sequence_upload": False,
            "blocking_proxy_states": dict(proxy_states),
            "blocking_proxy_error_count": len(proxy_errors),
            "current_route_counts": route_counts,
            "active_objectives": final_selection.get("active_objectives", []),
            "inactive_objectives": final_selection.get(
                "inactive_objectives", []
            ),
            "unmet_required_tiers": final_selection.get(
                "unmet_required_tiers", []
            ),
            "reuse_contract_checks": reuse_checks,
            "result_override_files": [
                str(path) for path in RESULT_OVERRIDE_FILES
            ],
        },
    )
    print(
        json.dumps(
            {
                "run_id": run_id,
                "run_directory": str(run_dir),
                "candidate_count": len(assessments),
                "blocking_proxy_states": dict(proxy_states),
                "blocking_proxy_error_count": len(proxy_errors),
                "route_counts": route_counts,
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
