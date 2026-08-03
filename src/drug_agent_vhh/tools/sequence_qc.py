from __future__ import annotations

import re
import time

from ..models import Candidate, TaskContext, ToolResult, ToolStatus
from .base import AgentTool


class SequenceQCTool(AgentTool):
    """Deterministic VHH input validation and basic liability scan."""

    name = "sequence_qc"
    version = "0.1.0"
    stage = "sequence_quality"

    def evaluate(
        self,
        candidate: Candidate,
        context: TaskContext,
    ) -> ToolResult:
        started = time.perf_counter()
        config = context.config.get("sequence_qc", {})
        sequence = candidate.sequence
        allowed = set(config.get("allowed_amino_acids", "ACDEFGHIKLMNPQRSTVWY"))
        minimum_length = int(config.get("minimum_length", 105))
        maximum_length = int(config.get("maximum_length", 150))
        minimum_cysteines = int(config.get("minimum_cysteines", 2))

        invalid = sorted(set(sequence) - allowed)
        cysteine_count = sequence.count("C")
        n_glycosylation_motifs = [
            match.group(0) for match in re.finditer(r"N[^P][ST]", sequence)
        ]
        flags: list[str] = []
        status = ToolStatus.PASS

        if not sequence:
            status = ToolStatus.FAIL
            flags.append("empty_sequence")
        if invalid:
            status = ToolStatus.FAIL
            flags.append("invalid_amino_acids:" + ",".join(invalid))
        if sequence and not minimum_length <= len(sequence) <= maximum_length:
            if status is not ToolStatus.FAIL:
                status = ToolStatus.WARNING
            flags.append(
                f"length_outside_configured_range:{len(sequence)}"
            )
        if sequence and cysteine_count < minimum_cysteines:
            if status is not ToolStatus.FAIL:
                status = ToolStatus.WARNING
            flags.append(f"low_cysteine_count:{cysteine_count}")
        if (
            n_glycosylation_motifs
            and config.get("n_glycosylation_motif_is_warning", True)
        ):
            if status is ToolStatus.PASS:
                status = ToolStatus.WARNING
            flags.append(
                "potential_n_glycosylation_motif:"
                + ",".join(n_glycosylation_motifs)
            )

        scores = {
            "sequence_length": len(sequence),
            "cysteine_count": cysteine_count,
            "invalid_amino_acid_count": len(invalid),
            "n_glycosylation_motif_count": len(n_glycosylation_motifs),
        }
        evidence = {
            "allowed_amino_acids": "".join(sorted(allowed)),
            "configured_length_range": [minimum_length, maximum_length],
            "n_glycosylation_pattern": "N-X-S/T where X is not P",
        }
        message = (
            "Basic sequence checks passed."
            if status is ToolStatus.PASS
            else "Review sequence quality flags before downstream modeling."
        )
        return ToolResult(
            tool_name=self.name,
            tool_version=self.version,
            stage=self.stage,
            status=status,
            scores=scores,
            flags=flags,
            evidence=evidence,
            message=message,
            duration_seconds=round(time.perf_counter() - started, 6),
        )
