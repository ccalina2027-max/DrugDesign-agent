from __future__ import annotations

import hashlib
import re
from pathlib import Path

from .models import Candidate


UNSAFE_CANDIDATE_ID = re.compile(r"[^A-Za-z0-9_.-]+")
MAX_CANDIDATE_ID_LENGTH = 100


def normalize_sequence(sequence: str) -> str:
    """Remove whitespace and return an uppercase amino-acid sequence."""
    return re.sub(r"\s+", "", sequence).upper()


def make_safe_candidate_id(raw_candidate_id: str) -> str:
    """Create a stable filename-safe ID while preserving the raw ID in metadata."""
    raw_candidate_id = raw_candidate_id.strip()
    safe_id = UNSAFE_CANDIDATE_ID.sub("_", raw_candidate_id).strip("._-")
    if not safe_id:
        raise ValueError("FASTA candidate ID is empty or unsafe.")
    if len(safe_id) > MAX_CANDIDATE_ID_LENGTH:
        suffix = hashlib.sha256(raw_candidate_id.encode("utf-8")).hexdigest()[:12]
        prefix_length = MAX_CANDIDATE_ID_LENGTH - len(suffix) - 1
        safe_id = f"{safe_id[:prefix_length]}-{suffix}"
    return safe_id


def read_fasta(path: str | Path) -> list[Candidate]:
    """Read one or more FASTA records without external dependencies."""
    fasta_path = Path(path)
    candidates: list[Candidate] = []
    header: str | None = None
    sequence_parts: list[str] = []

    def append_record() -> None:
        if header is None:
            return
        header_parts = header.split(maxsplit=1)
        raw_candidate_id = header_parts[0] if header_parts else ""
        description = header_parts[1] if len(header_parts) == 2 else ""
        candidate_id = make_safe_candidate_id(raw_candidate_id)
        candidates.append(
            Candidate(
                candidate_id=candidate_id,
                sequence=normalize_sequence("".join(sequence_parts)),
                description=description,
                metadata={
                    "source_fasta": str(fasta_path),
                    "original_fasta_id": raw_candidate_id,
                },
            )
        )

    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                append_record()
                header = line[1:].strip()
                sequence_parts = []
            else:
                if header is None:
                    raise ValueError("FASTA sequence encountered before a header.")
                sequence_parts.append(line)
    append_record()

    if not candidates:
        raise ValueError(f"No FASTA records found in {fasta_path}.")
    ids = [candidate.candidate_id for candidate in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError(
            "FASTA candidate IDs must remain unique after filename-safe "
            "normalization."
        )
    return candidates


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
