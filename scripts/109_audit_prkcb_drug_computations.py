from __future__ import annotations

import json
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
MD_DIR = DRUG_DIR / "md_meeko"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
PREPARED_PROTEIN = (
    ROOT
    / "work"
    / "drug_design"
    / "PRKCB_9S9T_wildtype_prepared_fragmented_v2.pdb"
)
LIGANDS = ("CHEMBL91829", "CHEMBL311543")


def kabsch(
    mobile: np.ndarray,
    reference: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    mobile_center = mobile.mean(axis=0)
    reference_center = reference.mean(axis=0)
    covariance = (
        (mobile - mobile_center).T @ (reference - reference_center)
    )
    u, _, vt = np.linalg.svd(covariance)
    if np.linalg.det(vt.T @ u.T) < 0:
        vt[-1] *= -1
    rotation = vt.T @ u.T
    translation = reference_center - mobile_center @ rotation
    return rotation, translation


def audit_trajectory(molecule_id: str) -> dict:
    topology_path = MD_DIR / f"{molecule_id}_final.pdb"
    reference_path = MD_DIR / f"{molecule_id}_production_start.pdb"
    dcd_path = MD_DIR / f"{molecule_id}_production.dcd"
    metrics = pd.read_csv(
        MD_DIR / f"{molecule_id}_structural_metrics.csv"
    )
    state = pd.read_csv(MD_DIR / f"{molecule_id}_state.csv")
    trajectory = md.load_dcd(str(dcd_path), top=str(topology_path))
    trajectory.image_molecules(inplace=True)
    topology = trajectory.topology
    protein_residues = {
        residue
        for residue in topology.residues
        if residue.name not in {"HOH", "NA", "CL", "UNK"}
    }
    ligand_residues = {
        residue for residue in topology.residues if residue.name == "UNK"
    }
    protein_ca = [
        atom.index
        for residue in protein_residues
        for atom in residue.atoms
        if atom.name == "CA"
    ]
    protein_heavy = [
        atom.index
        for residue in protein_residues
        for atom in residue.atoms
        if atom.element is not None and atom.element.symbol != "H"
    ]
    protein_heavy_resids = [
        atom.residue.index
        for residue in protein_residues
        for atom in residue.atoms
        if atom.element is not None and atom.element.symbol != "H"
    ]
    ligand_heavy = [
        atom.index
        for residue in ligand_residues
        for atom in residue.atoms
        if atom.element is not None and atom.element.symbol != "H"
    ]
    reference = md.load_pdb(str(reference_path)).xyz[0].astype(float)
    ca_to_ligand = np.linalg.norm(
        reference[protein_ca][:, None, :]
        - reference[ligand_heavy][None, :, :],
        axis=2,
    ).min(axis=1)
    binding_site_ca = [
        atom_index
        for atom_index, distance in zip(protein_ca, ca_to_ligand)
        if distance <= 1.2
    ]
    crystal_ids = set(
        pd.read_csv(CRYSTAL_CONTACTS)["uniprot_position"].astype(int)
    )
    prepared = md.load_pdb(str(PREPARED_PROTEIN))
    crystal_positions = {
        index
        for index, residue in enumerate(prepared.topology.residues)
        if residue.resSeq in crystal_ids
    }
    rows = []
    for frame_index, positions in enumerate(trajectory.xyz.astype(float)):
        ligand_rotation, ligand_translation = kabsch(
            positions[binding_site_ca],
            reference[binding_site_ca],
        )
        protein_rotation, protein_translation = kabsch(
            positions[protein_ca],
            reference[protein_ca],
        )
        ligand_aligned = (
            positions[ligand_heavy] @ ligand_rotation
            + ligand_translation
        )
        protein_aligned = (
            positions[protein_ca] @ protein_rotation
            + protein_translation
        )
        ligand_rmsd = float(
            np.sqrt(
                np.mean(
                    np.sum(
                        (
                            ligand_aligned
                            - reference[ligand_heavy]
                        )
                        ** 2,
                        axis=1,
                    )
                )
            )
        )
        protein_rmsd = float(
            np.sqrt(
                np.mean(
                    np.sum(
                        (
                            protein_aligned
                            - reference[protein_ca]
                        )
                        ** 2,
                        axis=1,
                    )
                )
            )
        )
        distances = np.linalg.norm(
            positions[protein_heavy][:, None, :]
            - positions[ligand_heavy][None, :, :],
            axis=2,
        ).min(axis=1)
        contacts = {
            residue_id
            for residue_id, keep in zip(
                protein_heavy_resids,
                distances <= 0.4,
            )
            if keep
        }
        rows.append(
            {
                "frame": frame_index,
                "time_ps": float(trajectory.time[frame_index]),
                "ligand_rmsd_nm": ligand_rmsd,
                "protein_rmsd_nm": protein_rmsd,
                "contact_residues": len(contacts),
                "crystal_contact_fraction": (
                    len(contacts & crystal_positions)
                    / len(crystal_positions)
                ),
            }
        )
    independent = pd.DataFrame(rows)
    contact_difference = np.max(
        np.abs(
            independent["crystal_contact_fraction"].to_numpy()
            - metrics["crystal_contact_fraction"].to_numpy()
        )
    )
    count_difference = int(
        np.max(
            np.abs(
                independent["contact_residues"].to_numpy()
                - metrics["contact_residues"].to_numpy()
            )
        )
    )
    ligand_rmsd_difference = float(
        np.max(
            np.abs(
                independent["ligand_rmsd_nm"].to_numpy()
                - metrics["ligand_heavy_rmsd_nm"].to_numpy()
            )
        )
    )
    protein_rmsd_difference = float(
        np.max(
            np.abs(
                independent["protein_rmsd_nm"].to_numpy()
                - metrics["protein_ca_rmsd_nm"].to_numpy()
            )
        )
    )
    return {
        "molecule_id": molecule_id,
        "frames_read": int(trajectory.n_frames),
        "atoms_per_frame": int(trajectory.n_atoms),
        "dcd_bytes": dcd_path.stat().st_size,
        "state_rows": len(state),
        "all_state_energies_finite": bool(
            np.isfinite(
                state[
                    [
                        "Potential Energy (kJ/mole)",
                        "Kinetic Energy (kJ/mole)",
                        "Temperature (K)",
                        "Box Volume (nm^3)",
                    ]
                ].to_numpy()
            ).all()
        ),
        "temperature_range_k": [
            float(state["Temperature (K)"].min()),
            float(state["Temperature (K)"].max()),
        ],
        "contact_count_max_abs_difference_vs_reporter": count_difference,
        "contact_fraction_max_abs_difference_vs_reporter": float(
            contact_difference
        ),
        "ligand_rmsd_max_abs_difference_vs_reporter_nm": (
            ligand_rmsd_difference
        ),
        "protein_rmsd_max_abs_difference_vs_reporter_nm": (
            protein_rmsd_difference
        ),
        "independent_production_reference_metrics": independent.to_dict(
            orient="records"
        ),
        "reported_reference_state": str(reference_path),
        "reproducibility_flag": "Production-start coordinates persisted.",
    }


def audit_selectivity() -> dict:
    raw = pd.read_csv(
        DRUG_DIR / "ruboxistaurin_analog_pkc_activities.csv"
    )
    raw["pchembl_value"] = pd.to_numeric(
        raw["pchembl_value"], errors="coerce"
    )
    usable = raw[
        raw["pchembl_value"].notna()
        & raw["target_symbol"].notna()
        & ~raw["is_cell_phenotype"]
    ].copy()
    rubox = usable[
        usable["analog_label"].eq("CHEMBL91829")
        & usable["assay_basis"].eq("enzyme")
    ]
    beta_max = float(
        rubox.loc[
            rubox["target_symbol"].eq("PRKCB"),
            "pchembl_value",
        ].max()
    )
    matched = []
    for (document_id, target), group in rubox.groupby(
        ["document_chembl_id", "target_symbol"]
    ):
        if target != "PRKCB":
            matched.append(
                {
                    "document": document_id,
                    "target": target,
                    "pchembl": float(group["pchembl_value"].median()),
                }
            )
    per_doc_beta = (
        rubox[rubox["target_symbol"].eq("PRKCB")]
        .groupby("document_chembl_id")["pchembl_value"]
        .median()
        .to_dict()
    )
    folds = []
    for row in matched:
        if row["document"] in per_doc_beta:
            folds.append(
                10
                ** (
                    per_doc_beta[row["document"]]
                    - row["pchembl"]
                )
            )
    return {
        "ruboxistaurin_prkcb_max_pchembl_from_raw": beta_max,
        "ruboxistaurin_minimum_matched_selectivity_fold_from_raw": (
            float(min(folds))
        ),
        "ruboxistaurin_median_matched_selectivity_fold_from_raw": (
            float(np.median(folds))
        ),
        "cross_document_max_pchembl_is_not_a_selection_metric": True,
    }


def main() -> None:
    report = {
        "trajectories": [
            audit_trajectory(molecule_id)
            for molecule_id in LIGANDS
        ],
        "selectivity": audit_selectivity(),
    }
    output = DRUG_DIR / "prkcb_drug_computation_audit_meeko.json"
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()

