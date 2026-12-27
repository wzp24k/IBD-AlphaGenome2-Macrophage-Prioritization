from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design"
FLEX_DIR = WORK_DIR / "vina_flexible" / "poses"
RECEPTOR = DRUG_DIR / "PRKCB_9S9T_receptor.pdbqt"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
FLEX_DOCK = DRUG_DIR / "ruboxistaurin_analog_flexible_docking.csv"
RANKING = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
CONTACT_OUTPUT = DRUG_DIR / "ruboxistaurin_analog_flexible_pose_contacts.csv"
RANKING_OUTPUT = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_analog_flexible_integration_audit.json"


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main() -> None:
    module_104 = load_module(
        ROOT / "scripts" / "104_audit_ruboxistaurin_docked_contacts.py",
        "contact_audit",
    )
    receptor = module_104.parse_pdbqt_atoms(RECEPTOR)
    crystal = pd.read_csv(CRYSTAL_CONTACTS)
    crystal_positions = set(crystal["uniprot_position"].astype(int))
    hotspot_positions = {404, 420, 422, 423, 424, 430, 473, 483}

    contact_rows = []
    for pose_path in sorted(FLEX_DIR.glob("*_flex.pdbqt")):
        molecule_id = pose_path.name.replace("_flex.pdbqt", "")
        ligand_atoms = module_104.primary_pose(pose_path)
        contacts = {}
        for ligand_atom in ligand_atoms:
            for receptor_atom in receptor:
                distance = module_104.math.dist(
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
        contact_rows.append(
            {
                "active_chembl_id": molecule_id,
                "flexible_pose_contact_residues": len(contact_positions),
                "flexible_crystal_contact_overlap": len(overlap),
                "flexible_crystal_contact_overlap_fraction": (
                    len(overlap) / len(crystal_positions)
                ),
                "flexible_variable_hotspots_contacted": len(hotspots),
                "flexible_variable_hotspot_residues": ";".join(
                    map(str, sorted(hotspots))
                ),
            }
        )
    contacts = pd.DataFrame(contact_rows)
    contacts.to_csv(CONTACT_OUTPUT, index=False)

    docking = pd.read_csv(FLEX_DOCK)
    flexible = docking.merge(contacts, on="active_chembl_id", how="left")
    flexible.to_csv(
        DRUG_DIR / "ruboxistaurin_analog_flexible_docking_with_contacts.csv",
        index=False,
    )
    ranking = pd.read_csv(RANKING)
    ranking = ranking.drop(
        columns=[
            "vina_flexible_affinity_kcal_mol",
            "flexible_torsions",
            "flexible_crystal_contact_overlap_fraction",
            "flexible_variable_hotspots_contacted",
            "flexible_docking_geometry_score",
        ],
        errors="ignore",
    )
    ranking = ranking.merge(
        flexible[
            [
                "active_chembl_id",
                "vina_flexible_affinity_kcal_mol",
                "flexible_torsions",
                "flexible_crystal_contact_overlap_fraction",
                "flexible_variable_hotspots_contacted",
            ]
        ],
        on="active_chembl_id",
        how="left",
    )
    ranking["docking_score_norm"] = ranking[
        "docking_score_norm"
    ].fillna(0)
    flexible_norm = (
        (-ranking["vina_flexible_affinity_kcal_mol"] - 6) / 4
    ).clip(0, 1)
    ranking["flexible_docking_geometry_score"] = (
        0.70 * flexible_norm
        + 0.30
        * ranking["flexible_crystal_contact_overlap_fraction"].fillna(0)
    )
    has_flex = ranking["vina_flexible_affinity_kcal_mol"].notna()
    ranking.loc[has_flex, "docking_geometry_score"] = ranking.loc[
        has_flex, "flexible_docking_geometry_score"
    ]
    ranking["docking_only_score"] = (
        0.55 * ranking["docking_geometry_score"]
        + 0.30 * ranking["admet_proxy_score"]
        + 0.15 * ranking["similarity"] / 100
    )
    ranking["integrated_measured_score"] = (
        0.40 * ranking["activity_score_norm"]
        + 0.30 * ranking["selectivity_score_norm"]
        + 0.20 * ranking["docking_geometry_score"]
        + 0.10 * ranking["admet_proxy_score"]
    )
    measured = ranking["prkcb_max_pchembl"].notna()
    ranking.loc[~measured, "integrated_measured_score"] = np.nan
    ranking["integrated_tier"] = np.select(
        [
            measured
            & ranking["integrated_measured_score"].ge(0.75)
            & ranking["docking_geometry_score"].ge(0.35)
            & ranking["ro5_pass"],
            measured & ranking["integrated_measured_score"].ge(0.55),
            measured,
        ],
        ["A_measured_lead", "B_measured_followup", "C_measured"],
        default="D_virtual_or_unmeasured",
    )
    ranking = ranking.sort_values(
        ["integrated_measured_score", "docking_only_score"],
        ascending=False,
        na_position="last",
    )
    ranking.to_csv(RANKING_OUTPUT, index=False)

    audit = {
        "flexible_poses": len(contacts),
        "flexible_docking_success": int(
            docking["vina_returncode"].eq(0).sum()
        ),
        "flexible_affinity_present": int(
            docking["vina_flexible_affinity_kcal_mol"].notna().sum()
        ),
        "ruboxistaurin_flexible_affinity": float(
            docking.loc[
                docking["active_chembl_id"].eq("CHEMBL91829"),
                "vina_flexible_affinity_kcal_mol",
            ].iloc[0]
        ),
        "ruboxistaurin_flexible_contact_fraction": float(
            contacts.loc[
                contacts["active_chembl_id"].eq("CHEMBL91829"),
                "flexible_crystal_contact_overlap_fraction",
            ].iloc[0]
        ),
        "all_checks_pass": bool(
            len(contacts) == 15
            and docking["vina_returncode"].eq(0).all()
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(
        ranking.loc[measured]
        .head(15)[
            [
                "active_chembl_id",
                "prkcb_max_pchembl",
                "minimum_matched_selectivity_fold",
                "vina_flexible_affinity_kcal_mol",
                "flexible_crystal_contact_overlap_fraction",
                "integrated_measured_score",
                "integrated_tier",
            ]
        ]
        .to_string(index=False)
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
