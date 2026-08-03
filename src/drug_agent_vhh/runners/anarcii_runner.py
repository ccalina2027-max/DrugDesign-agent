from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import load_request, write_response


def _cdr(
    numbering: list[tuple[tuple[int, str], str]],
    first: int,
    last: int,
) -> tuple[str, list[str]]:
    residues: list[str] = []
    positions: list[str] = []
    for (number, insertion), residue in numbering:
        if first <= number <= last:
            if residue == "-":
                continue
            residues.append(residue)
            positions.append(f"{number}{insertion.strip()}")
    return "".join(residues), positions


def main() -> None:
    request, response_path = load_request()
    candidate = request["candidate"]
    parameters = request["model"]["parameters"]
    thresholds = request["model"]["thresholds"]

    from anarcii import Anarcii

    model = Anarcii(
        seq_type=str(parameters.get("seq_type", "vhh")),
        mode=str(parameters.get("mode", "accuracy")),
        batch_size=int(parameters.get("batch_size", 32)),
        cpu=bool(parameters.get("cpu", False)),
        ncpu=int(parameters.get("ncpu", -1)),
        verbose=False,
    )
    outputs = model.number(
        {candidate["candidate_id"]: candidate["sequence"]}
    )
    scheme = str(parameters.get("scheme", "imgt"))
    if scheme != "imgt":
        outputs = model.to_scheme(scheme)
    result = outputs[candidate["candidate_id"]]
    numbering = result.get("numbering")
    if not numbering:
        write_response(
            response_path,
            {
                "status": "ERROR",
                "flags": ["numbering_failed"],
                "evidence": {"model_error": result.get("error")},
                "message": "ANARCII could not number this sequence.",
            },
        )
        return

    cdr1, cdr1_positions = _cdr(numbering, 27, 38)
    cdr2, cdr2_positions = _cdr(numbering, 56, 65)
    cdr3, cdr3_positions = _cdr(numbering, 105, 117)
    score = float(result["score"])
    minimum_score = float(thresholds.get("minimum_numbering_score", 19.0))
    status = "PASS" if score >= minimum_score else "WARNING"
    flags = [] if status == "PASS" else ["low_numbering_score"]
    numbered = [
        {
            "position": f"{number}{insertion.strip()}",
            "residue": residue,
        }
        for (number, insertion), residue in numbering
        if residue != "-"
    ]
    write_response(
        response_path,
        {
            "status": status,
            "scores": {
                "numbering_score": score,
                "numbered_residue_count": len(numbered),
                "cdr1_length": len(cdr1),
                "cdr2_length": len(cdr2),
                "cdr3_length": len(cdr3),
            },
            "flags": flags,
            "evidence": {
                "scheme": scheme,
                "chain_type": result.get("chain_type"),
                "query_start": result.get("query_start"),
                "query_end": result.get("query_end"),
                "cdr_definition": {
                    "CDR1": "IMGT 27-38",
                    "CDR2": "IMGT 56-65",
                    "CDR3": "IMGT 105-117",
                },
                "cdrs": {
                    "CDR1": {"sequence": cdr1, "positions": cdr1_positions},
                    "CDR2": {"sequence": cdr2, "positions": cdr2_positions},
                    "CDR3": {"sequence": cdr3, "positions": cdr3_positions},
                },
                "numbering": numbered,
            },
            "message": "VHH numbering and IMGT CDR extraction completed.",
        },
    )


if __name__ == "__main__":
    main()
