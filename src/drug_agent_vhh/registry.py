from __future__ import annotations

from typing import Any

from .tools.base import AgentTool
from .tools.configured_model import ConfiguredModelTool, MODEL_METADATA
from .tools.sequence_qc import SequenceQCTool


def build_tools(config: dict[str, Any]) -> list[AgentTool]:
    """Build tools in the configured order without hard-coding model instances."""
    model_specs = config.get("models", {})
    order = config.get("workflow", {}).get(
        "tool_order",
        [
            "sequence_qc",
            "anarcii",
            "esmc_sequence_risk",
            "tnp",
            "abnativ2",
            "netmhciipan43",
            "boltz2",
            "nanobind",
        ],
    )
    tools: list[AgentTool] = []
    for key in order:
        if key == "sequence_qc":
            tools.append(SequenceQCTool())
            continue
        if key not in MODEL_METADATA:
            raise ValueError(f"workflow.tool_order contains unknown tool: {key}")
        spec = model_specs.get(key)
        if not isinstance(spec, dict):
            raise ValueError(f"Missing model configuration: models.{key}")
        tools.append(ConfiguredModelTool(key, spec))
    return tools


def doctor_models(config: dict[str, Any]) -> list[dict[str, object]]:
    return [tool.healthcheck() for tool in build_tools(config)]


def model_catalog(config: dict[str, Any]) -> list[dict[str, object]]:
    catalog: list[dict[str, object]] = []
    for tool in build_tools(config):
        item = tool.healthcheck()
        item["replaceable"] = True
        item["parameters_from_config"] = True
        catalog.append(item)
    return catalog
