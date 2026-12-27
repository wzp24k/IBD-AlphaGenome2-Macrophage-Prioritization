from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
DOCK_DIR = DRUG_DIR / "docking_poses"
RECEPTOR = DRUG_DIR / "PRKCB_9S9T_receptor.pdbqt"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
RANKING = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
OUTPUT = DRUG_DIR / "ruboxistaurin_analog_pose_contacts.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_analog_pose_contact_audit.json"


def parse_pdbqt_atoms(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms.append(
            {
                "residue": line[17:20].strip(),
                "residue_number": int(line[22:26].strip()),
                "atom": line[12:16].strip(),
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return atoms


def primary_pose(path: Path) -> list[dict]:
    atoms = []
    in_model = False
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms.append(
            {
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return atoms


def main() -> None:
    receptor = [
        atom
        for atom in parse_pdbqt_atoms(RECEPTOR)
        if atom["residue"] != "LIG"
    ]
    crystal = pd.read_csv(CRYSTAL_CONTACTS)
    crystal_positions = set(
        crystal["uniprot_position"].astype(int).tolist()
    )
    hotspot_positions = {424, 473, 483, 404, 420, 422, 423, 430}
    ranking = pd.read_csv(RANKING).set_index("active_chembl_id")

    rows = []
    for pose_path in sorted(DOCK_DIR.glob("*_dock.pdbqt")):
        molecule_id = pose_path.name.replace("_dock.pdbqt", "")
        ligand_atoms = primary_pose(pose_path)
        contacts = {}
        for ligand_atom in ligand_atoms:
            for receptor_atom in receptor:
                distance = math.dist(
                    (
                        ligand_atom["x"],
                        ligand_atom["y"],
                        ligand_atom["z"],
                    ),
                    (
                        receptor_atom["x"],
                        receptor_atom["y"],
                        receptor_atom["z"],
                    ),
                )
                if distance <= 4.0:
                    position = receptor_atom["residue_number"]
                    contacts[position] = min(
                        contacts.get(position, 99.0),
                        distance,
                    )
        contact_positions = set(contacts)
        overlap = contact_positions & crystal_positions
        hotspots = contact_positions & hotspot_positions
        row = {
            "active_chembl_id": molecule_id,
            "pose_contact_residues": len(contact_positions),
            "crystal_contact_overlap": len(overlap),
            "crystal_contact_overlap_fraction": (
                len(overlap) / len(crystal_positions)
                if crystal_positions
                else np.nan
            ),
            "variable_hotspots_contacted": len(hotspots),
            "variable_hotspot_residues": ";".join(
                map(str, sorted(hotspots))
            ),
            "pose_contact_residue_list": ";".join(
                map(str, sorted(contact_positions))
            ),
        }
        if molecule_id in ranking.index:
            row["prkcb_max_pchembl"] = ranking.loc[
                molecule_id, "prkcb_max_pchembl"
            ]
            row["minimum_matched_selectivity_fold"] = ranking.loc[
                molecule_id, "minimum_matched_selectivity_fold"
            ]
            row["vina_affinity_kcal_mol"] = ranking.loc[
                molecule_id, "vina_affinity_kcal_mol"
            ]
        rows.append(row)
    table = pd.DataFrame(rows).sort_values(
        [
            "crystal_contact_overlap_fraction",
            "variable_hotspots_contacted",
        ],
        ascending=False,
    )
    table.to_csv(OUTPUT, index=False)
    audit = {
        "poses_audited": len(table),
        "poses_with_any_crystal_contact_overlap": int(
            table["crystal_contact_overlap"].gt(0).sum()
        ),
        "poses_with_variable_hotspot_contact": int(
            table["variable_hotspots_contacted"].gt(0).sum()
        ),
        "all_checks_pass": bool(
            len(table) == 39
            and table["crystal_contact_overlap_fraction"].notna().all()
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(
        table.head(25)[
            [
                "active_chembl_id",
                "vina_affinity_kcal_mol",
                "prkcb_max_pchembl",
                "minimum_matched_selectivity_fold",
                "crystal_contact_overlap_fraction",
                "variable_hotspots_contacted",
            ]
        ].to_string(index=False)
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
