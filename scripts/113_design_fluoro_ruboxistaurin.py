from __future__ import annotations

import concurrent.futures
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import (
    AllChem,
    Crippen,
    Descriptors,
    Lipinski,
    QED,
    rdMolDescriptors,
)


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design" / "designed_fluoro"
RECEPTOR = WORK_DIR.parent / "vina_corrected" / "PRKCB_WT.pdbqt"
VINA = WORK_DIR.parent / "tools" / "vina_1.2.7_win.exe"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
PDB_PATH = WORK_DIR.parent / "9S9T.pdb"
OUTPUT = DRUG_DIR / "ruboxistaurin_fluoro_design.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_fluoro_design_audit.json"
RUBOX_SMILES = (
    "CN(C)C[C@@H]1CCn2cc(c3ccccc32)C2=C(C(=O)NC2=O)"
    "c2cn(c3ccccc23)CCO1"
)
MAX_WORKERS = 8
CPU_PER_DOCK = 5
EXHAUSTIVENESS = 12


def aromatic_ch_sites() -> list[int]:
    molecule = Chem.MolFromSmiles(RUBOX_SMILES)
    rings = molecule.GetRingInfo().AtomRings()
    benzene_rings = [
        ring
        for ring in rings
        if len(ring) == 6
        and all(molecule.GetAtomWithIdx(index).GetIsAromatic() for index in ring)
    ]
    sites = []
    for atom in molecule.GetAtoms():
        if (
            atom.GetSymbol() == "C"
            and atom.GetIsAromatic()
            and atom.GetTotalNumHs() == 1
            and any(atom.GetIdx() in ring for ring in benzene_rings)
        ):
            sites.append(atom.GetIdx())
    return sorted(set(sites))


def make_fluoro(atom_index: int) -> Chem.Mol:
    hydrogenated = Chem.AddHs(Chem.MolFromSmiles(RUBOX_SMILES))
    editable = Chem.RWMol(hydrogenated)
    hydrogen_indices = [
        neighbor.GetIdx()
        for neighbor in editable.GetAtomWithIdx(atom_index).GetNeighbors()
        if neighbor.GetAtomicNum() == 1
    ]
    if len(hydrogen_indices) != 1:
        raise RuntimeError(f"Expected one hydrogen at atom {atom_index}")
    editable.GetAtomWithIdx(hydrogen_indices[0]).SetAtomicNum(9)
    molecule = editable.GetMol()
    Chem.SanitizeMol(molecule)
    molecule.SetProp("_Name", f"RBX-F{atom_index:02d}")
    molecule.SetProp("ruboxistaurin_atom_index", str(atom_index))
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261227 + atom_index
    params.useRandomCoords = True
    embedding = AllChem.EmbedMolecule(molecule, params)
    if embedding != 0:
        raise RuntimeError(f"Embedding failed for atom {atom_index}")
    try:
        AllChem.MMFFOptimizeMolecule(
            molecule,
            maxIters=2000,
            mmffVariant="MMFF94",
        )
    except Exception:
        pass
    return molecule


def descriptors(molecule: Chem.Mol) -> dict:
    return {
        "molecular_weight": Descriptors.MolWt(molecule),
        "crippen_logp": Crippen.MolLogP(molecule),
        "tpsa": Descriptors.TPSA(molecule),
        "hbd": Lipinski.NumHDonors(molecule),
        "hba": Lipinski.NumHAcceptors(molecule),
        "rotatable_bonds": Lipinski.NumRotatableBonds(molecule),
        "qed": QED.qed(molecule),
        "formal_charge": Chem.GetFormalCharge(molecule),
        "heavy_atoms": rdMolDescriptors.CalcNumHeavyAtoms(molecule),
    }


def prepare_ligand(item: tuple[str, str]) -> tuple[str, str]:
    molecule_id, sdf_path = item
    output = WORK_DIR / "ligands" / f"{molecule_id}.pdbqt"
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "meeko.cli.mk_prepare_ligand",
            "-i",
            sdf_path,
            "-o",
            str(output),
            "--charge_model",
            "gasteiger",
            "--add_index_map",
        ],
        capture_output=True,
        text=True,
        timeout=300,
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr)
    return molecule_id, str(output)


def crystal_center() -> tuple[float, float, float]:
    coordinates = []
    for line in PDB_PATH.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == "LY4":
            coordinates.append(
                [
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ]
            )
    import numpy as np

    return tuple(np.mean(np.asarray(coordinates), axis=0))


def affinity(path: Path) -> float:
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        match = re.search(
            r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)",
            line,
        )
        if match:
            return float(match.group(1))
    return float("nan")


def dock(item: tuple[str, str, int]) -> dict:
    molecule_id, ligand_path, seed = item
    output = WORK_DIR / "poses" / f"{molecule_id}.pdbqt"
    center = crystal_center()
    result = subprocess.run(
        [
            str(VINA),
            "--receptor",
            str(RECEPTOR),
            "--ligand",
            ligand_path,
            "--center_x",
            f"{center[0]:.3f}",
            "--center_y",
            f"{center[1]:.3f}",
            "--center_z",
            f"{center[2]:.3f}",
            "--size_x",
            "16.0",
            "--size_y",
            "16.0",
            "--size_z",
            "16.0",
            "--exhaustiveness",
            str(EXHAUSTIVENESS),
            "--num_modes",
            "12",
            "--energy_range",
            "5",
            "--cpu",
            str(CPU_PER_DOCK),
            "--seed",
            str(seed),
            "--out",
            str(output),
            "--verbosity",
            "0",
        ],
        capture_output=True,
        text=True,
        timeout=1800,
    )
    return {
        "molecule_id": molecule_id,
        "vina_returncode": result.returncode,
        "vina_affinity_kcal_mol": (
            affinity(output) if output.exists() else float("nan")
        ),
        "pose_path": str(output) if output.exists() else None,
    }


def first_pose_atoms(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                }
            )
    return atoms


def receptor_atoms(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "residue": int(line[22:26]),
                    "xyz": [
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    ],
                }
            )
    return atoms


def contacts(
    pose_path: Path,
    receptor: list[dict],
    crystal_positions: set[int],
) -> dict:
    import numpy as np

    ligand = first_pose_atoms(pose_path)
    ligand_xyz = np.asarray(
        [[atom["x"], atom["y"], atom["z"]] for atom in ligand]
    )
    receptor_xyz = np.asarray([atom["xyz"] for atom in receptor])
    receptor_residues = np.asarray(
        [atom["residue"] for atom in receptor]
    )
    minimum = np.linalg.norm(
        receptor_xyz[:, None, :] - ligand_xyz[None, :, :],
        axis=2,
    ).min(axis=1)
    contacted = set(
        receptor_residues[minimum <= 4.0].astype(int).tolist()
    )
    crystallographic = contacted & crystal_positions
    return {
        "contact_residues": len(contacted),
        "crystal_contact_overlap": len(crystallographic),
        "crystal_contact_fraction": (
            len(crystallographic) / len(crystal_positions)
        ),
    }


def main() -> None:
    RDLogger.DisableLog("rdApp.*")
    for directory in ("sdf", "ligands", "poses"):
        (WORK_DIR / directory).mkdir(parents=True, exist_ok=True)
    sites = aromatic_ch_sites()
    rows = []
    seen = set()
    for site in sites:
        molecule = make_fluoro(site)
        smiles = Chem.MolToSmiles(
            Chem.RemoveHs(molecule),
            isomericSmiles=True,
        )
        if smiles in seen:
            continue
        seen.add(smiles)
        molecule_id = f"RBX-F{site:02d}"
        molecule.SetProp("_Name", molecule_id)
        molecule.SetProp("canonical_isomeric_smiles", smiles)
        sdf_path = WORK_DIR / "sdf" / f"{molecule_id}.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(molecule)
        writer.close()
        rows.append(
            {
                "molecule_id": molecule_id,
                "ruboxistaurin_atom_index": site,
                "canonical_isomeric_smiles": smiles,
                "sdf_path": str(sdf_path),
                **descriptors(molecule),
            }
        )
    table = pd.DataFrame(rows)
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        prepared = list(
            executor.map(
                prepare_ligand,
                list(zip(table["molecule_id"], table["sdf_path"])),
            )
        )
    ligand_paths = dict(prepared)
    jobs = [
        (
            molecule_id,
            ligand_paths[molecule_id],
            20262000 + index,
        )
        for index, molecule_id in enumerate(table["molecule_id"])
    ]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        docking = list(executor.map(dock, jobs))
    table = table.merge(
        pd.DataFrame(docking),
        on="molecule_id",
        how="left",
    )
    crystal_positions = set(
        pd.read_csv(CRYSTAL_CONTACTS)["uniprot_position"].astype(int)
    )
    receptor = receptor_atoms(RECEPTOR)
    contact_rows = [
        contacts(Path(row.pose_path), receptor, crystal_positions)
        for row in table.itertuples()
        if row.vina_returncode == 0 and row.pose_path
    ]
    table = pd.concat([table, pd.DataFrame(contact_rows)], axis=1)
    table["ro5_pass"] = (
        table["molecular_weight"].le(500)
        & table["crippen_logp"].le(5)
        & table["hbd"].le(5)
        & table["hba"].le(10)
    )
    geometry = (
        (-table["vina_affinity_kcal_mol"] - 6.0) / 4.0
    ).clip(0, 1)
    table["design_score"] = (
        0.55 * geometry
        + 0.30 * table["crystal_contact_fraction"]
        + 0.15 * table["qed"]
    )
    table = table.sort_values(
        ["design_score", "vina_affinity_kcal_mol"],
        ascending=False,
    )
    table.to_csv(OUTPUT, index=False)
    audit = {
        "starting_ruboxistaurin": RUBOX_SMILES,
        "single_fluoro_aromatic_positions_tested": len(table),
        "docking_success": int(table["vina_returncode"].eq(0).sum()),
        "parallel_docking_processes": MAX_WORKERS,
        "cpu_per_docking_process": CPU_PER_DOCK,
        "maximum_concurrent_cpu": MAX_WORKERS * CPU_PER_DOCK,
        "receptor": "wild-type D427 PRKCB prepared with Meeko",
        "all_checks_pass": bool(
            table["vina_returncode"].eq(0).all()
            and table["vina_affinity_kcal_mol"].notna().all()
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(
        table[
            [
                "molecule_id",
                "ruboxistaurin_atom_index",
                "molecular_weight",
                "crippen_logp",
                "tpsa",
                "qed",
                "vina_affinity_kcal_mol",
                "crystal_contact_fraction",
                "design_score",
            ]
        ].to_string(index=False)
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

