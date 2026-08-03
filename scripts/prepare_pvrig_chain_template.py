from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract the experimental PVRIG chain A from 9E6Y."
    )
    parser.add_argument("--input", required=True, help="Source 9E6Y PDB.")
    parser.add_argument("--output", required=True, help="PVRIG-only PDB.")
    parser.add_argument(
        "--chain", default="A", help="Source/auth chain ID (default: A)."
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    source = Path(args.input).resolve()
    output = Path(args.output).resolve()
    chain = str(args.chain)
    if len(chain) != 1:
        raise ValueError("PDB chain ID must be exactly one character")
    if output.exists() and not args.force:
        raise FileExistsError(f"Output already exists: {output}")

    source_lines = source.read_text(encoding="utf-8").splitlines()
    sequence_records = [
        line
        for line in source_lines
        if line.startswith("SEQRES") and line[11].strip() == chain
    ]
    selected = [
        line
        for line in source_lines
        if line.startswith(("ATOM  ", "HETATM")) and line[21].strip() == chain
    ]
    atom_count = sum(line.startswith("ATOM  ") for line in selected)
    if atom_count == 0:
        raise ValueError(f"No ATOM records found for chain {chain}: {source}")
    if not sequence_records:
        raise ValueError(f"No SEQRES records found for chain {chain}: {source}")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        "\n".join(
            [
                "REMARK 950 EXPERIMENTAL PVRIG CHAIN A TEMPLATE EXTRACTED FROM 9E6Y",
                "REMARK 950 PVRL2 CHAIN D AND ALL OTHER CHAINS ARE EXCLUDED",
                *sequence_records,
                *selected,
                "TER",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    manifest = {
        "source_path": str(source),
        "source_sha256": sha256_file(source),
        "source_structure": "https://www.rcsb.org/structure/9E6Y",
        "source_method": "X-RAY DIFFRACTION",
        "source_resolution_angstrom": 2.20,
        "selected_auth_chain": chain,
        "molecule": "human PVRIG extracellular domain",
        "excluded_template_chains": "all non-A chains, including PVRL2 chain D",
        "output_path": str(output),
        "output_sha256": sha256_file(output),
        "atom_record_count": atom_count,
        "generation_script": str(Path(__file__).resolve()),
        "claim_limit": (
            "The template fixes only the target-chain experimental conformation; "
            "it does not provide or force a VHH binding pose."
        ),
    }
    manifest_path = output.with_suffix(output.suffix + ".manifest.json")
    manifest_path.write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
