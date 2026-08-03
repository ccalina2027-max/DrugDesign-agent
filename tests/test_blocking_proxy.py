from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path


RUNNERS = Path(__file__).resolve().parents[1] / "src" / "drug_agent_vhh" / "runners"
sys.path.insert(0, str(RUNNERS))

from blocking_proxy import evaluate_blocking_proxy


ATOM_HEADERS = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_seq_id",
    "auth_seq_id",
    "pdbx_PDB_ins_code",
    "label_asym_id",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "label_entity_id",
    "auth_asym_id",
    "auth_comp_id",
    "B_iso_or_equiv",
    "pdbx_PDB_model_num",
]


def cif_atom(
    serial: int,
    chain: str,
    sequence_id: int,
    x: float,
    y: float,
    z: float,
    entity: int,
) -> str:
    return (
        f"ATOM {serial} C CA . ALA {sequence_id} {sequence_id} ? "
        f"{chain} {x} {y} {z} 1 {entity} {chain} ALA 80 1"
    )


def pdb_atom(
    serial: int,
    chain: str,
    sequence_id: int,
    x: float,
    y: float,
    z: float,
) -> str:
    return (
        f"ATOM  {serial:5d} {'CA':^4s} {'ALA':>3s} {chain}{sequence_id:4d}"
        f"    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00           C"
    )


class BlockingProxyTest(unittest.TestCase):
    def test_interface_overlap_and_aligned_ligand_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            prediction = root / "prediction.cif"
            reference = root / "reference.pdb"
            interface = root / "interface.csv"
            prediction.write_text(
                "\n".join(
                    ["loop_"]
                    + [f"_atom_site.{header}" for header in ATOM_HEADERS]
                    + [
                        cif_atom(1, "A", 1, 0, 0, 0, 1),
                        cif_atom(2, "A", 2, 5, 0, 0, 1),
                        cif_atom(3, "A", 3, 0, 5, 0, 1),
                        cif_atom(4, "B", 1, 0, 0, 2, 2),
                        cif_atom(5, "B", 2, 5, 0, 2, 2),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            reference.write_text(
                "\n".join(
                    [
                        pdb_atom(1, "A", 1, 0, 0, 0),
                        pdb_atom(2, "A", 2, 5, 0, 0),
                        pdb_atom(3, "A", 3, 0, 5, 0),
                        pdb_atom(4, "D", 32, 0, 0, 2.2),
                        pdb_atom(5, "D", 33, 5, 0, 2.2),
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            interface.write_text(
                "pvrig_uniprot_position,pvrig_residue,pvrl2_uniprot_contacts_within_4p5A\n41,A,66\n42,A,67\n",
                encoding="utf-8",
            )

            scores, evidence, flags = evaluate_blocking_proxy(
                prediction,
                reference,
                interface,
                {
                    "interface_iptm_warning": 0.5,
                    "blocking_minimum_interface_overlap_residues": 2,
                    "blocking_minimum_ligand_overlap_vhh_residues": 2,
                },
                binding_iptm=0.2,
            )

        self.assertAlmostEqual(scores["blocking_interface_coverage"], 1.0)
        self.assertEqual(
            scores["blocking_interface_residue_overlap_count"],
            2,
        )
        self.assertAlmostEqual(
            scores["pvrl2_steric_overlap_vhh_residue_fraction"],
            1.0,
        )
        self.assertAlmostEqual(
            scores["reference_target_alignment_ca_rmsd_angstrom"],
            0.0,
            places=6,
        )
        self.assertEqual(
            evidence["state"],
            "INTERFACE_COMPETITION_SUPPORTED",
        )
        self.assertFalse(evidence["single_run_confidence_gate_enabled"])
        self.assertEqual(flags, [])


if __name__ == "__main__":
    unittest.main()
