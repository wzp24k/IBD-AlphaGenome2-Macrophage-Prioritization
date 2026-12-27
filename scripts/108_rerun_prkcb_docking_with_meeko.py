from __future__ import annotations

import argparse
import concurrent.futures
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design"
CORRECTED_DIR = WORK_DIR / "vina_corrected"
LIGAND_DIR = CORRECTED_DIR / "ligands"
POSE_DIR = CORRECTED_DIR / "poses"
LOG_DIR = CORRECTED_DIR / "logs"
RECEPTOR = CORRECTED_DIR / "PRKCB_WT.pdbqt"
PUBCHEM = DRUG_DIR / "ruboxistaurin_analog_pubchem_3d.csv"
OLD_FLEX_DOCK = DRUG_DIR / "ruboxistaurin_analog_flexible_docking.csv"
LIBRARY = DRUG_DIR / "ruboxistaurin_chembl_analog_priorities.csv"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
PDB_PATH = WORK_DIR / "9S9T.pdb"
VINA = WORK_DIR / "tools" / "vina_1.2.7_win.exe"
OUTPUT = DRUG_DIR / "ruboxistaurin_analog_vina_meeko_docking.csv"
CONTACT_OUTPUT = (
    DRUG_DIR / "ruboxistaurin_analog_vina_meeko_pose_contacts.csv"
)
AUDIT = DRUG_DIR / "ruboxistaurin_analog_vina_meeko_audit.json"

MAX_WORKERS = 12
CPU_PER_DOCK = 3
GRID_SIZE = 16.0
EXHAUSTIVENESS = 8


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
    return tuple(np.mean(np.asarray(coordinates), axis=0))


def prepare_ligand(item: tuple[str, str]) -> tuple[str, int, str]:
    molecule_id, sdf_path = item
    output = LIGAND_DIR / f"{molecule_id}.pdbqt"
    command = [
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
    ]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=300,
    )
    (LOG_DIR / f"{molecule_id}_meeko.log").write_text(
        result.stdout + "\n" + result.stderr,
        encoding="utf-8",
    )
    if result.returncode != 0 or not output.exists():
        raise RuntimeError(f"Meeko failed for {molecule_id}: {result.stderr}")
    atom_count = sum(
        line.startswith(("ATOM  ", "HETATM"))
        for line in output.read_text(
            encoding="utf-8", errors="ignore"
        ).splitlines()
    )
    return molecule_id, atom_count, str(output)


def first_affinity(path: Path) -> float:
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


def dock(item: tuple[str, str], reuse_existing: bool) -> dict:
    molecule_id, ligand_path = item
    output = POSE_DIR / f"{molecule_id}_meeko.pdbqt"
    center = crystal_center()
    command = [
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
        f"{GRID_SIZE:.1f}",
        "--size_y",
        f"{GRID_SIZE:.1f}",
        "--size_z",
        f"{GRID_SIZE:.1f}",
        "--exhaustiveness",
        str(EXHAUSTIVENESS),
        "--num_modes",
        "9",
        "--energy_range",
        "5",
        "--cpu",
        str(CPU_PER_DOCK),
        "--seed",
        str(20261227 + sum(ord(char) for char in molecule_id)),
        "--out",
        str(output),
        "--verbosity",
        "0",
    ]
    if reuse_existing and output.exists():
        pose_models = sum(
            line.startswith("MODEL")
            for line in output.read_text(
                encoding="utf-8", errors="ignore"
            ).splitlines()
        )
        return {
            "active_chembl_id": molecule_id,
            "vina_returncode": 0,
            "vina_meeko_affinity_kcal_mol": first_affinity(output),
            "vina_pose_models": pose_models,
            "vina_meeko_pose_path": str(output),
        }
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=1800,
    )
    (LOG_DIR / f"{molecule_id}_vina.log").write_text(
        result.stdout + "\n" + result.stderr,
        encoding="utf-8",
    )
    pose_models = 0
    if output.exists():
        pose_models = sum(
            line.startswith("MODEL")
            for line in output.read_text(
                encoding="utf-8", errors="ignore"
            ).splitlines()
        )
    return {
        "active_chembl_id": molecule_id,
        "vina_returncode": result.returncode,
        "vina_meeko_affinity_kcal_mol": (
            first_affinity(output) if output.exists() else float("nan")
        ),
        "vina_pose_models": pose_models,
        "vina_meeko_pose_path": str(output) if output.exists() else None,
    }


def parse_pdbqt(path: Path, first_model_only: bool) -> list[dict]:
    atoms = []
    started = False
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if first_model_only and line.startswith("MODEL"):
            if started:
                break
            started = True
            continue
        if first_model_only and line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atoms.append(
            {
                "residue": line[17:20].strip(),
                "residue_number": int(line[22:26]),
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return atoms


def contact_row(
    molecule_id: str,
    pose_path: Path,
    receptor: list[dict],
    crystal_positions: set[int],
) -> dict:
    ligand = parse_pdbqt(pose_path, first_model_only=True)
    ligand_xyz = np.asarray(
        [[atom["x"], atom["y"], atom["z"]] for atom in ligand]
    )
    protein_xyz = np.asarray(
        [[atom["x"], atom["y"], atom["z"]] for atom in receptor]
    )
    protein_positions = np.asarray(
        [atom["residue_number"] for atom in receptor]
    )
    distances = np.linalg.norm(
        protein_xyz[:, None, :] - ligand_xyz[None, :, :],
        axis=2,
    ).min(axis=1)
    contact_positions = set(
        protein_positions[distances <= 4.0].astype(int).tolist()
    )
    overlap = contact_positions & crystal_positions
    variable = {
        404,
        420,
        422,
        423,
        424,
        430,
        473,
        483,
    }
    return {
        "active_chembl_id": molecule_id,
        "meeko_pose_contact_residues": len(contact_positions),
        "meeko_crystal_contact_overlap": len(overlap),
        "meeko_crystal_contact_overlap_fraction": (
            len(overlap) / len(crystal_positions)
        ),
        "meeko_variable_hotspots_contacted": len(
            contact_positions & variable
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--all-library", action="store_true")
    parser.add_argument("--reuse-existing", action="store_true")
    args = parser.parse_args()
    for directory in (LIGAND_DIR, POSE_DIR, LOG_DIR):
        directory.mkdir(parents=True, exist_ok=True)
    if not RECEPTOR.exists():
        raise FileNotFoundError(RECEPTOR)
    selection_file = LIBRARY if args.all_library else OLD_FLEX_DOCK
    selected = pd.read_csv(selection_file)["active_chembl_id"].tolist()
    pubchem = pd.read_csv(PUBCHEM).set_index("active_chembl_id")
    jobs = [
        (molecule_id, str(pubchem.loc[molecule_id, "sdf_path"]))
        for molecule_id in selected
    ]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        prepared = list(executor.map(prepare_ligand, jobs))
    if args.prepare_only:
        print(json.dumps(prepared, indent=2))
        return

    dock_jobs = [
        (molecule_id, str(LIGAND_DIR / f"{molecule_id}.pdbqt"))
        for molecule_id in selected
    ]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        docking = pd.DataFrame(
            executor.map(
                lambda item: dock(item, args.reuse_existing),
                dock_jobs,
            )
        )
    docking = docking.merge(
        pd.DataFrame(
            prepared,
            columns=["active_chembl_id", "meeko_pdbqt_atoms", "_path"],
        ).drop(columns="_path"),
        on="active_chembl_id",
        how="left",
    )
    docking.to_csv(OUTPUT, index=False)

    receptor = [
        atom
        for atom in parse_pdbqt(RECEPTOR, first_model_only=False)
        if atom["residue"] != "LIG"
    ]
    crystal_positions = set(
        pd.read_csv(CRYSTAL_CONTACTS)["uniprot_position"].astype(int)
    )
    contacts = pd.DataFrame(
        [
            contact_row(
                row.active_chembl_id,
                Path(row.vina_meeko_pose_path),
                receptor,
                crystal_positions,
            )
            for row in docking.itertuples()
            if row.vina_returncode == 0 and row.vina_meeko_pose_path
        ]
    )
    contacts.to_csv(CONTACT_OUTPUT, index=False)
    audit = {
        "ligands_prepared_by_meeko": len(prepared),
        "docking_jobs": len(docking),
        "docking_success": int(docking["vina_returncode"].eq(0).sum()),
        "all_poses_have_affinity": bool(
            docking["vina_meeko_affinity_kcal_mol"].notna().all()
        ),
        "worker_processes": MAX_WORKERS,
        "cpu_per_docking_process": CPU_PER_DOCK,
        "maximum_concurrent_vina_cpu": MAX_WORKERS * CPU_PER_DOCK,
        "receptor_variant": "wild-type D427",
        "preparation": "Meeko vina preset, merged nonpolar hydrogens",
    }
    audit["all_checks_pass"] = bool(
        audit["ligands_prepared_by_meeko"] == len(selected)
        and audit["docking_success"] == len(selected)
        and audit["all_poses_have_affinity"]
    )
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(docking.to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

