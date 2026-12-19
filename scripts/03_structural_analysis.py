#!/usr/bin/env python3
"""Reproduce the experimental and AlphaFold structural measurements."""

from __future__ import annotations

import copy
import shutil
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import DSSP, MMCIFParser, PDBParser, ShrakeRupley

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (
    AA3_TO_1, MAX_ASA, PROCESSED, RESULTS, ROOT, TABLES,
    heavy_atoms, minimum_distance, protein_residues, write_tsv,
)


def simplified_secondary_structure(code: str) -> str:
    if code in {"H", "G", "I"}:
        return "helix"
    if code in {"E", "B"}:
        return "sheet"
    return "loop"


def kabsch_rmsd(mobile: np.ndarray, reference: np.ndarray) -> float:
    mobile_centered = mobile - mobile.mean(axis=0)
    reference_centered = reference - reference.mean(axis=0)
    u_matrix, _, vt_matrix = np.linalg.svd(mobile_centered.T @ reference_centered)
    rotation = u_matrix @ vt_matrix
    if np.linalg.det(rotation) < 0:
        vt_matrix[-1] *= -1
        rotation = u_matrix @ vt_matrix
    translation = reference.mean(axis=0) - mobile.mean(axis=0) @ rotation
    fitted = mobile @ rotation + translation
    return float(np.sqrt(np.mean(np.sum((fitted - reference) ** 2, axis=1))))


def main() -> None:
    cif_path = ROOT / "structures" / "experimental" / "6TP5.cif"
    af_path = ROOT / "structures" / "alphafold" / "AF-Q9NXG6-F1-model_v6.pdb"
    structure = MMCIFParser(QUIET=True, auth_chains=True, auth_residues=True).get_structure("6TP5", cif_path)
    model = structure[0]
    residues = {
        (chain_id, int(residue.id[1])): residue
        for chain_id in ("A", "B")
        for residue in protein_residues(model[chain_id])
    }

    dssp_executable = shutil.which("mkdssp")
    if dssp_executable is None:
        raise RuntimeError("mkdssp 4.6.1 is required for the published secondary-structure analysis")
    dssp = DSSP(model, str(cif_path), dssp=dssp_executable, file_type="MMCIF")

    sasa_values: dict[tuple[str, int], float] = {}
    for chain_id in ("A", "B"):
        chain_copy = copy.deepcopy(model[chain_id])
        # The published calculation retained the resolved non-polymer atoms in
        # each isolated crystallographic chain when determining solvent access.
        ShrakeRupley(probe_radius=1.4, n_points=960).compute(chain_copy, level="A")
        for residue in protein_residues(chain_copy):
            position = int(residue.id[1])
            amino_acid = AA3_TO_1[residue.resname]
            absolute_sasa = sum(float(atom.sasa) for atom in residue.get_atoms())
            sasa_values[(chain_id, position)] = absolute_sasa / MAX_ASA[amino_acid]

    iron = {}
    for chain_id in ("A", "B"):
        iron[chain_id] = next(
            residue for residue in model[chain_id]
            if residue.resname == "FE2"
        )

    structural_rows = []
    contact_rows = []
    salt_rows = []
    charged_glu = {"OE1", "OE2"}
    charged_arg = {"NE", "NH1", "NH2"}
    for chain_id in ("A", "B"):
        for residue in protein_residues(model[chain_id]):
            position = int(residue.id[1])
            amino_acid = AA3_TO_1[residue.resname]
            iron_distance, residue_atom, iron_atom = minimum_distance(residue, iron[chain_id])
            dssp_key = (chain_id, residue.id)
            dssp_code = dssp[dssp_key][2] if dssp_key in dssp else "-"
            structural_rows.append({
                "chain": chain_id,
                "position": position,
                "residue": amino_acid,
                "secondary_structure": simplified_secondary_structure(dssp_code),
                "DSSP_code": dssp_code,
                "relative_SASA": sasa_values[(chain_id, position)],
                "distance_to_Fe2_A": iron_distance,
                "closest_residue_atom_to_Fe2": residue_atom,
                "closest_Fe2_atom": iron_atom,
            })

        e312 = residues[(chain_id, 312)]
        for (other_chain, position), other in residues.items():
            if other_chain != chain_id or position == 312 or abs(position - 312) <= 1:
                continue
            distance, e_atom, other_atom = minimum_distance(e312, other)
            if distance <= 4.5:
                contact_rows.append({
                    "chain": chain_id,
                    "E312_atom": e_atom,
                    "partner_position": position,
                    "partner_residue": AA3_TO_1[other.resname],
                    "partner_atom": other_atom,
                    "minimum_distance_A": distance,
                    "contact_threshold_A": 4.5,
                })

        r358 = residues[(chain_id, 358)]
        for atom_e in heavy_atoms(e312):
            for atom_r in heavy_atoms(r358):
                if atom_e.name in charged_glu and atom_r.name in charged_arg:
                    distance = float(np.linalg.norm(atom_e.coord - atom_r.coord))
                    if distance <= 4.0:
                        salt_rows.append({
                            "chain": chain_id,
                            "residue_pair": "Glu312-Arg358",
                            "atom_pair": f"{atom_e.name}-{atom_r.name}",
                            "distance_A": distance,
                            "criterion": "charged-atom distance <= 4.0 A",
                        })

    write_tsv(PROCESSED / "all_residue_structural_metrics.tsv", structural_rows)
    write_tsv(TABLES / "E312_contacts.tsv", contact_rows)
    write_tsv(TABLES / "E312_R358_potential_salt_bridge.tsv", salt_rows)

    af_model = PDBParser(QUIET=True).get_structure("AlphaFold", af_path)[0]
    af_chain = next(af_model.get_chains())
    af_residues = {
        int(residue.id[1]): residue for residue in protein_residues(af_chain)
    }
    plddt_rows = []
    for position, residue in af_residues.items():
        plddt_rows.append({
            "position": position,
            "residue": AA3_TO_1[residue.resname],
            "pLDDT": float(np.mean([atom.bfactor for atom in residue.get_atoms()])),
        })
    write_tsv(PROCESSED / "plddt_per_residue.tsv", plddt_rows)

    rmsd = {}
    for chain_id in ("A", "B"):
        common = sorted(
            position for position, af_residue in af_residues.items()
            if (chain_id, position) in residues
            and "CA" in af_residue and "CA" in residues[(chain_id, position)]
        )
        mobile = np.array([af_residues[position]["CA"].coord for position in common])
        reference = np.array([residues[(chain_id, position)]["CA"].coord for position in common])
        rmsd[chain_id] = (len(common), kabsch_rmsd(mobile, reference))

    plddt_values = [row["pLDDT"] for row in plddt_rows]
    e312_plddt = next(row["pLDDT"] for row in plddt_rows if row["position"] == 312)
    summary = [
        {"metric": "AlphaFold mean pLDDT", "chain": "NA", "value": np.mean(plddt_values), "unit": "score"},
        {"metric": "AlphaFold E312 pLDDT", "chain": "NA", "value": e312_plddt, "unit": "score"},
    ]
    for chain_id in ("A", "B"):
        e312_row = next(row for row in structural_rows if row["chain"] == chain_id and row["position"] == 312)
        bridge = min(row["distance_A"] for row in salt_rows if row["chain"] == chain_id)
        summary.extend([
            {"metric": "E312 relative SASA", "chain": chain_id, "value": e312_row["relative_SASA"], "unit": "fraction"},
            {"metric": "E312 minimum distance to Fe2", "chain": chain_id, "value": e312_row["distance_to_Fe2_A"], "unit": "A"},
            {"metric": "E312-R358 minimum charged-atom distance", "chain": chain_id, "value": bridge, "unit": "A"},
            {"metric": "AlphaFold-to-6TP5 all-common-CA RMSD", "chain": chain_id, "value": rmsd[chain_id][1], "unit": "A"},
            {"metric": "AlphaFold-to-6TP5 common CA count", "chain": chain_id, "value": rmsd[chain_id][0], "unit": "residues"},
        ])
    write_tsv(RESULTS / "03_structural_summary.tsv", summary)


if __name__ == "__main__":
    main()
