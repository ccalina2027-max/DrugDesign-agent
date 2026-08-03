from __future__ import annotations

import csv
import shlex
from pathlib import Path
from typing import Any


Atom = dict[str, Any]


def _is_hydrogen(element: str, atom_name: str) -> bool:
    normalized = element.strip().upper()
    if normalized:
        return normalized in {"H", "D"}
    return atom_name.strip().upper().startswith(("H", "D"))


def parse_boltz_cif_atoms(path: str | Path) -> list[Atom]:
    """Parse the simple atom_site loop written by the pinned Boltz version."""
    source = Path(path)
    headers: list[str] = []
    rows: list[Atom] = []
    for raw_line in source.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if line.startswith("_atom_site."):
            headers.append(line.split(".", 1)[1])
            continue
        if not line.startswith(("ATOM ", "HETATM ")):
            continue
        values = shlex.split(line)
        if len(values) != len(headers):
            raise ValueError(
                "Unexpected Boltz mmCIF atom_site row width: "
                f"values={len(values)} headers={len(headers)}"
            )
        item = dict(zip(headers, values, strict=True))
        element = item.get("type_symbol", "")
        atom_name = item["label_atom_id"]
        if _is_hydrogen(element, atom_name):
            continue
        sequence_value = item["label_seq_id"]
        if sequence_value in {".", "?"}:
            continue
        rows.append(
            {
                "chain": item["label_asym_id"],
                "sequence_id": int(sequence_value),
                "atom_name": atom_name,
                "residue_name": item["label_comp_id"],
                "xyz": (
                    float(item["Cartn_x"]),
                    float(item["Cartn_y"]),
                    float(item["Cartn_z"]),
                ),
            }
        )
    if not rows:
        raise ValueError(f"No polymer atoms were parsed from Boltz mmCIF: {source}")
    return rows


def parse_pdb_atoms(path: str | Path, chains: set[str]) -> list[Atom]:
    source = Path(path)
    rows: list[Atom] = []
    for line in source.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  "):
            continue
        chain = line[21].strip()
        if chain not in chains:
            continue
        alternate_location = line[16].strip()
        if alternate_location not in {"", "A"}:
            continue
        atom_name = line[12:16].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if _is_hydrogen(element, atom_name):
            continue
        rows.append(
            {
                "chain": chain,
                "sequence_id": int(line[22:26]),
                "atom_name": atom_name,
                "residue_name": line[17:20].strip(),
                "xyz": (
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ),
            }
        )
    if not rows:
        raise ValueError(f"No requested-chain atoms were parsed from PDB: {source}")
    return rows


def load_interface_positions(path: str | Path) -> set[int]:
    source = Path(path)
    positions: set[int] = set()
    with source.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "pvrig_uniprot_position",
            "pvrl2_uniprot_contacts_within_4p5A",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "Interface CSV lacks required columns "
                f"{sorted(missing)}: {source}"
            )
        for row in reader:
            if row["pvrl2_uniprot_contacts_within_4p5A"].strip():
                positions.add(int(row["pvrig_uniprot_position"]))
    if not positions:
        raise ValueError(f"Interface CSV contains no positions: {source}")
    return positions


def _chain(atoms: list[Atom], chain_id: str) -> list[Atom]:
    selected = [atom for atom in atoms if atom["chain"] == chain_id]
    if not selected:
        raise ValueError(f"No atoms found for chain {chain_id}")
    return selected


def _ca_coordinates(atoms: list[Atom]) -> dict[int, tuple[float, float, float]]:
    return {
        int(atom["sequence_id"]): atom["xyz"]
        for atom in atoms
        if atom["atom_name"] == "CA"
    }


def _alignment(
    reference_target_atoms: list[Atom],
    predicted_target_atoms: list[Atom],
) -> tuple[Any, Any, Any, float, int]:
    import numpy as np

    reference_ca = _ca_coordinates(reference_target_atoms)
    predicted_ca = _ca_coordinates(predicted_target_atoms)
    common = sorted(set(reference_ca) & set(predicted_ca))
    if len(common) < 3:
        raise ValueError(
            "At least three common target CA atoms are required for alignment"
        )
    reference = np.asarray([reference_ca[index] for index in common], dtype=float)
    predicted = np.asarray([predicted_ca[index] for index in common], dtype=float)
    reference_center = reference.mean(axis=0)
    predicted_center = predicted.mean(axis=0)
    centered_reference = reference - reference_center
    centered_predicted = predicted - predicted_center
    left, _, right_t = np.linalg.svd(
        centered_reference.T @ centered_predicted
    )
    rotation = left @ right_t
    if np.linalg.det(rotation) < 0:
        left[:, -1] *= -1
        rotation = left @ right_t
    aligned = centered_reference @ rotation + predicted_center
    rmsd = float(
        np.sqrt(np.mean(np.sum((aligned - predicted) ** 2, axis=1)))
    )
    return rotation, reference_center, predicted_center, rmsd, len(common)


def _transform_atoms(
    atoms: list[Atom],
    rotation: Any,
    reference_center: Any,
    predicted_center: Any,
) -> list[Atom]:
    import numpy as np

    coordinates = np.asarray([atom["xyz"] for atom in atoms], dtype=float)
    transformed = (
        (coordinates - reference_center) @ rotation + predicted_center
    )
    output: list[Atom] = []
    for atom, xyz in zip(atoms, transformed, strict=True):
        updated = dict(atom)
        updated["xyz"] = tuple(float(value) for value in xyz)
        output.append(updated)
    return output


def _candidate_ca_in_reference_frame(
    predicted_candidate_atoms: list[Atom],
    rotation: Any,
    reference_center: Any,
    predicted_center: Any,
) -> dict[str, list[float]]:
    """Map predicted VHH CA coordinates back into the 9E6Y target frame."""
    import numpy as np

    candidate_ca = [
        atom for atom in predicted_candidate_atoms if atom["atom_name"] == "CA"
    ]
    if not candidate_ca:
        raise ValueError("No candidate CA atoms are available for pose comparison")
    coordinates = np.asarray([atom["xyz"] for atom in candidate_ca], dtype=float)
    transformed = (
        (coordinates - predicted_center) @ rotation.T + reference_center
    )
    return {
        str(int(atom["sequence_id"])): [float(value) for value in xyz]
        for atom, xyz in zip(candidate_ca, transformed, strict=True)
    }


def _contact_residues(
    left_atoms: list[Atom],
    right_atoms: list[Atom],
    cutoff_angstrom: float,
) -> set[int]:
    import numpy as np

    right = np.asarray([atom["xyz"] for atom in right_atoms], dtype=float)
    cutoff_squared = cutoff_angstrom * cutoff_angstrom
    residues: set[int] = set()
    for start in range(0, len(left_atoms), 128):
        chunk = left_atoms[start : start + 128]
        left = np.asarray([atom["xyz"] for atom in chunk], dtype=float)
        squared = np.sum((left[:, None, :] - right[None, :, :]) ** 2, axis=2)
        mask = np.any(squared <= cutoff_squared, axis=1)
        residues.update(
            int(atom["sequence_id"])
            for atom, contacted in zip(chunk, mask, strict=True)
            if bool(contacted)
        )
    return residues


def _close_pair_count(
    left_atoms: list[Atom],
    right_atoms: list[Atom],
    cutoff_angstrom: float,
) -> int:
    import numpy as np

    right = np.asarray([atom["xyz"] for atom in right_atoms], dtype=float)
    cutoff_squared = cutoff_angstrom * cutoff_angstrom
    total = 0
    for start in range(0, len(left_atoms), 128):
        left = np.asarray(
            [atom["xyz"] for atom in left_atoms[start : start + 128]],
            dtype=float,
        )
        squared = np.sum((left[:, None, :] - right[None, :, :]) ** 2, axis=2)
        total += int(np.sum(squared <= cutoff_squared))
    return total


def evaluate_blocking_proxy(
    prediction_cif: str | Path,
    reference_pdb: str | Path,
    interface_csv: str | Path,
    thresholds: dict[str, object],
    binding_iptm: float | None,
    target_chain: str = "A",
    candidate_chain: str = "B",
    reference_target_chain: str = "A",
    reference_ligand_chain: str = "D",
    target_uniprot_start: int = 41,
) -> tuple[dict[str, float | int], dict[str, Any], list[str]]:
    predicted = parse_boltz_cif_atoms(prediction_cif)
    reference = parse_pdb_atoms(
        reference_pdb,
        {reference_target_chain, reference_ligand_chain},
    )
    predicted_target = _chain(predicted, target_chain)
    predicted_candidate = _chain(predicted, candidate_chain)
    reference_target = _chain(reference, reference_target_chain)
    reference_ligand = _chain(reference, reference_ligand_chain)
    rotation, ref_center, pred_center, rmsd, aligned_ca_count = _alignment(
        reference_target,
        predicted_target,
    )
    aligned_ligand = _transform_atoms(
        reference_ligand,
        rotation,
        ref_center,
        pred_center,
    )

    contact_cutoff = float(
        thresholds.get("blocking_contact_distance_angstrom", 4.5)
    )
    overlap_cutoff = float(
        thresholds.get("blocking_ligand_overlap_distance_angstrom", 4.5)
    )
    clash_cutoff = float(
        thresholds.get("blocking_atomic_clash_distance_angstrom", 2.5)
    )
    target_contact_ids = _contact_residues(
        predicted_target,
        predicted_candidate,
        contact_cutoff,
    )
    target_contact_uniprot = {
        target_uniprot_start + sequence_id - 1
        for sequence_id in target_contact_ids
    }
    interface_positions = load_interface_positions(interface_csv)
    interface_overlap = target_contact_uniprot & interface_positions
    candidate_ligand_overlap = _contact_residues(
        predicted_candidate,
        aligned_ligand,
        overlap_cutoff,
    )
    candidate_residue_count = len(
        {int(atom["sequence_id"]) for atom in predicted_candidate}
    )
    interface_coverage = len(interface_overlap) / len(interface_positions)
    epitope_interface_fraction = (
        len(interface_overlap) / len(target_contact_ids)
        if target_contact_ids
        else 0.0
    )
    ligand_overlap_fraction = (
        len(candidate_ligand_overlap) / candidate_residue_count
        if candidate_residue_count
        else 0.0
    )
    scores: dict[str, float | int] = {
        "blocking_interface_residue_overlap_count": len(interface_overlap),
        "blocking_interface_coverage": interface_coverage,
        "binding_epitope_interface_fraction": epitope_interface_fraction,
        "pvrl2_steric_overlap_vhh_residue_count": len(candidate_ligand_overlap),
        "pvrl2_steric_overlap_vhh_residue_fraction": ligand_overlap_fraction,
        "pvrl2_atomic_clash_pair_count": _close_pair_count(
            predicted_candidate,
            aligned_ligand,
            clash_cutoff,
        ),
        "reference_target_alignment_ca_rmsd_angstrom": rmsd,
    }

    minimum_interface = int(
        thresholds.get("blocking_minimum_interface_overlap_residues", 3)
    )
    minimum_ligand_overlap = int(
        thresholds.get("blocking_minimum_ligand_overlap_vhh_residues", 3)
    )
    binding_threshold = float(
        thresholds.get("interface_iptm_warning", 0.5)
    )
    alignment_warning = float(
        thresholds.get("blocking_alignment_rmsd_warning_angstrom", 3.0)
    )
    confidence_gate_enabled = bool(
        thresholds.get("blocking_single_run_confidence_gate_enabled", False)
    )
    flags: list[str] = []
    if confidence_gate_enabled and (
        binding_iptm is None
        or binding_iptm < binding_threshold
        or rmsd > alignment_warning
    ):
        state = "INSUFFICIENT_STRUCTURAL_CONFIDENCE"
        flags.append("blocking_proxy_insufficient_structural_confidence")
    elif (
        len(interface_overlap) >= minimum_interface
        and len(candidate_ligand_overlap) >= minimum_ligand_overlap
    ):
        state = "INTERFACE_COMPETITION_SUPPORTED"
    elif not interface_overlap and not candidate_ligand_overlap:
        state = "INTERFACE_COMPETITION_NOT_SUPPORTED"
        flags.append("blocking_proxy_no_interface_competition_support")
    else:
        state = "INTERFACE_COMPETITION_REVIEW"
        flags.append("blocking_proxy_borderline_interface_competition")

    evidence = {
        "state": state,
        "target_contact_uniprot_positions": sorted(target_contact_uniprot),
        "interface_overlap_uniprot_positions": sorted(interface_overlap),
        "reference_interface_uniprot_positions": sorted(interface_positions),
        "candidate_residues_overlapping_aligned_pvrl2": sorted(
            candidate_ligand_overlap
        ),
        "candidate_ca_coordinates_in_reference_target_frame": (
            _candidate_ca_in_reference_frame(
                predicted_candidate,
                rotation,
                ref_center,
                pred_center,
            )
        ),
        "aligned_target_ca_count": aligned_ca_count,
        "single_run_confidence_gate_enabled": confidence_gate_enabled,
        "distance_thresholds_angstrom": {
            "target_candidate_contact": contact_cutoff,
            "candidate_aligned_pvrl2_overlap": overlap_cutoff,
            "atomic_clash": clash_cutoff,
        },
        "interpretation": (
            "This is an uncalibrated structural competition proxy. The single-"
            "run iPTM value is retained as a continuous feature and, by default, "
            "does not gate this geometry state. Neither this proxy nor agreement "
            "between samples proves PVRIG-PVRL2 blockade."
        ),
    }
    return scores, evidence, flags
