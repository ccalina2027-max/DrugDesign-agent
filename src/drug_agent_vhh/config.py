from __future__ import annotations

import json
from pathlib import Path
from typing import Any


STANDARD_AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


DEFAULT_CONFIG: dict[str, Any] = {
    "project": {
        "name": "DrugDesign Agent VHH",
        "target": "PVRIG",
        "ligand": "PVRL2",
        "intended_mechanism": "block_PVRIG_PVRL2",
        "molecular_format": "monomeric_VHH",
    },
    "workflow": {"pipeline_version": "0.1.0", "fail_fast": False},
    "sequence_qc": {
        "minimum_length": 105,
        "maximum_length": 150,
        "minimum_cysteines": 2,
        "allowed_amino_acids": "ACDEFGHIKLMNPQRSTVWY",
        "n_glycosylation_motif_is_warning": True,
    },
}


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    """Load JSON configuration, using built-in defaults when no path is supplied."""
    if path is None:
        config = json.loads(json.dumps(DEFAULT_CONFIG))
    else:
        with Path(path).open("r", encoding="utf-8") as handle:
            config = json.load(handle)
    return validate_config(config)


def validate_config(config: object) -> dict[str, Any]:
    """Validate configuration early so failures are explicit and reproducible."""
    if not isinstance(config, dict):
        raise ValueError("Configuration root must be a JSON object.")

    project = config.get("project")
    if not isinstance(project, dict):
        raise ValueError("Configuration field 'project' must be an object.")
    required_project_keys = {
        "target",
        "ligand",
        "intended_mechanism",
        "molecular_format",
    }
    missing = sorted(
        key for key in required_project_keys if not project.get(key)
    )
    if missing:
        raise ValueError(
            "Missing required project configuration: " + ", ".join(missing)
        )

    workflow = config.get("workflow", {})
    if not isinstance(workflow, dict):
        raise ValueError("Configuration field 'workflow' must be an object.")

    sequence_qc = config.get("sequence_qc")
    if not isinstance(sequence_qc, dict):
        raise ValueError("Configuration field 'sequence_qc' must be an object.")

    integer_fields = (
        "minimum_length",
        "maximum_length",
        "minimum_cysteines",
    )
    parsed: dict[str, int] = {}
    for key in integer_fields:
        try:
            parsed[key] = int(sequence_qc[key])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(
                f"sequence_qc.{key} must be an integer."
            ) from exc
    if parsed["minimum_length"] <= 0:
        raise ValueError("sequence_qc.minimum_length must be positive.")
    if parsed["maximum_length"] < parsed["minimum_length"]:
        raise ValueError(
            "sequence_qc.maximum_length must be at least minimum_length."
        )
    if parsed["minimum_cysteines"] < 0:
        raise ValueError(
            "sequence_qc.minimum_cysteines cannot be negative."
        )

    allowed = sequence_qc.get("allowed_amino_acids")
    if not isinstance(allowed, str) or not allowed:
        raise ValueError(
            "sequence_qc.allowed_amino_acids must be a non-empty string."
        )
    unsupported = sorted(set(allowed) - STANDARD_AMINO_ACIDS)
    if unsupported:
        raise ValueError(
            "sequence_qc.allowed_amino_acids contains unsupported symbols: "
            + ",".join(unsupported)
        )
    tool_order = workflow.get("tool_order", ["sequence_qc"])
    if (
        not isinstance(tool_order, list)
        or not tool_order
        or not all(isinstance(item, str) and item for item in tool_order)
    ):
        raise ValueError(
            "workflow.tool_order must be a non-empty list of tool names."
        )

    configured_model_keys = [item for item in tool_order if item != "sequence_qc"]
    models = config.get("models", {})
    if configured_model_keys and not isinstance(models, dict):
        raise ValueError("Configuration field 'models' must be an object.")
    for model_key in configured_model_keys:
        spec = models.get(model_key) if isinstance(models, dict) else None
        if not isinstance(spec, dict):
            raise ValueError(f"Missing model configuration: models.{model_key}")
        if not isinstance(spec.get("enabled"), bool):
            raise ValueError(f"models.{model_key}.enabled must be a boolean.")
        if not isinstance(spec.get("integration_state"), str):
            raise ValueError(
                f"models.{model_key}.integration_state must be a string."
            )
        decision_role = spec.get("decision_role", "active")
        if decision_role not in {"active", "shadow"}:
            raise ValueError(
                f"models.{model_key}.decision_role must be active or shadow."
            )
        if not isinstance(spec.get("python"), str) or not spec["python"]:
            raise ValueError(f"models.{model_key}.python must be a path string.")
        if not isinstance(spec.get("parameters", {}), dict):
            raise ValueError(
                f"models.{model_key}.parameters must be an object."
            )
        if not isinstance(spec.get("thresholds", {}), dict):
            raise ValueError(
                f"models.{model_key}.thresholds must be an object."
            )
        if not isinstance(spec.get("paths", {}), dict):
            raise ValueError(f"models.{model_key}.paths must be an object.")
        required_paths = spec.get("required_paths", [])
        if not isinstance(required_paths, list) or not all(
            isinstance(item, str) for item in required_paths
        ):
            raise ValueError(
                f"models.{model_key}.required_paths must be a list of paths."
            )
        required_files = spec.get("required_files", [])
        if not isinstance(required_files, list):
            raise ValueError(
                f"models.{model_key}.required_files must be a list."
            )
        for index, requirement in enumerate(required_files):
            if (
                not isinstance(requirement, dict)
                or not isinstance(requirement.get("path"), str)
                or not requirement["path"]
            ):
                raise ValueError(
                    f"models.{model_key}.required_files[{index}].path "
                    "must be a path string."
                )
            minimum_bytes = requirement.get("minimum_bytes", 0)
            if (
                not isinstance(minimum_bytes, int)
                or isinstance(minimum_bytes, bool)
                or minimum_bytes < 0
            ):
                raise ValueError(
                    f"models.{model_key}.required_files[{index}]."
                    "minimum_bytes must be a non-negative integer."
                )

    selection = config.get("selection", {})
    if selection and not isinstance(selection, dict):
        raise ValueError("Configuration field 'selection' must be an object.")

    def validate_objectives(value: object, field: str) -> list[dict[str, Any]]:
        if not isinstance(value, list):
            raise ValueError(f"{field} must be a list.")
        for index, objective in enumerate(value):
            if not isinstance(objective, dict):
                raise ValueError(f"{field}[{index}] must be an object.")
            for key in ("tool", "score"):
                if not isinstance(objective.get(key), str) or not objective[key]:
                    raise ValueError(
                        f"{field}[{index}].{key} must be a non-empty string."
                    )
            if objective.get("direction") not in {"maximize", "minimize"}:
                raise ValueError(f"{field}[{index}].direction is invalid.")
        return value

    if isinstance(selection, dict):
        objectives = selection.get("objectives", [])
        tiers = selection.get("objective_tiers")
        validate_objectives(objectives, "selection.objectives")
        if tiers is not None:
            if objectives:
                raise ValueError(
                    "Use selection.objectives or selection.objective_tiers, not both."
                )
            if not isinstance(tiers, list) or not tiers:
                raise ValueError(
                    "selection.objective_tiers must be a non-empty list."
                )
            names: set[str] = set()
            for index, tier in enumerate(tiers):
                field = f"selection.objective_tiers[{index}]"
                if not isinstance(tier, dict):
                    raise ValueError(f"{field} must be an object.")
                name = tier.get("name")
                if not isinstance(name, str) or not name:
                    raise ValueError(f"{field}.name must be a non-empty string.")
                if name in names:
                    raise ValueError(
                        f"selection.objective_tiers contains duplicate name: {name}"
                    )
                names.add(name)
                tier_objectives = validate_objectives(
                    tier.get("objectives", []),
                    f"{field}.objectives",
                )
                minimum = tier.get("minimum_active_objectives", 0)
                if (
                    not isinstance(minimum, int)
                    or isinstance(minimum, bool)
                    or minimum < 0
                    or minimum > len(tier_objectives)
                ):
                    raise ValueError(
                        f"{field}.minimum_active_objectives must be between "
                        "zero and the number of tier objectives."
                    )
        review_rules = selection.get("review_only_flags", [])
        if not isinstance(review_rules, list):
            raise ValueError("selection.review_only_flags must be a list.")
        for index, rule in enumerate(review_rules):
            field = f"selection.review_only_flags[{index}]"
            if not isinstance(rule, dict):
                raise ValueError(f"{field} must be an object.")
            tool = rule.get("tool")
            if not isinstance(tool, str) or not tool:
                raise ValueError(
                    f"{field}.tool must be a non-empty string."
                )
            flags = rule.get("flags")
            if (
                not isinstance(flags, list)
                or not flags
                or not all(
                    isinstance(flag, str) and flag for flag in flags
                )
            ):
                raise ValueError(
                    f"{field}.flags must be a non-empty list of strings."
                )
    return config
