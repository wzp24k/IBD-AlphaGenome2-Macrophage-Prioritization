from __future__ import annotations

import concurrent.futures
import json
import math
import os
import re
import subprocess
import sys
import time
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design"
TOOLS_DIR = WORK_DIR / "tools"
VINA = TOOLS_DIR / "vina_1.2.7_win.exe"
PDB_PATH = WORK_DIR / "9S9T.pdb"
RECEPTOR_DIR = WORK_DIR / "vina" / "receptor"
LIGAND_DIR = WORK_DIR / "vina" / "ligands"
DOCK_DIR = WORK_DIR / "vina" / "poses"
PUBCHEM_DIR = WORK_DIR / "pubchem_3d"
ANALOG_LIBRARY = DRUG_DIR / "ruboxistaurin_chembl_analog_library.csv"
ANALOG_PRIORITIES = DRUG_DIR / "ruboxistaurin_chembl_analog_priorities.csv"
MAX_WORKERS = 12
GRID_SIZE = 26.0
EXHAUSTIVENESS = 4


def pubchem_cid(smiles: str) -> int | None:
    session = requests.Session()
    session.trust_env = False
    response = session.get(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/"
        f"{urllib.parse.quote(smiles, safe='')}/cids/JSON",
        timeout=60,
    )
    if response.status_code == 404:
        return None
    response.raise_for_status()
    identifiers = response.json().get("IdentifierList", {}).get("CID", [])
    return int(identifiers[0]) if identifiers else None


def fetch_pubchem_3d(
    item: tuple[str, str | None],
) -> tuple[str, int | None, str | None]:
    molecule_id, smiles = item
    if not smiles:
        return molecule_id, None, None
    cached = sorted(PUBCHEM_DIR.glob(f"{molecule_id}_*.sdf"))
    if cached:
        cid_text = cached[0].stem.rsplit("_", 1)[-1]
        cid = int(cid_text) if cid_text.isdigit() else None
        return molecule_id, cid, str(cached[0])
    try:
        cid = None
        for attempt in range(4):
            cid = pubchem_cid(smiles)
            if cid is not None:
                break
            time.sleep(2**attempt)
        if cid is None:
            return molecule_id, None, None
        response = None
        for attempt in range(4):
            session = requests.Session()
            session.trust_env = False
            response = session.get(
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/record/SDF",
                params={"record_type": "3d"},
                timeout=90,
            )
            if response.status_code == 200:
                break
            time.sleep(2**attempt)
        if response is None or response.status_code != 200:
            return molecule_id, cid, None
        path = PUBCHEM_DIR / f"{molecule_id}_{cid}.sdf"
        path.write_text(response.text, encoding="utf-8")
        return molecule_id, cid, str(path)
    except Exception:
        return molecule_id, None, None


def pdbqt_atom_type(element: str, protein: bool = False) -> str:
    element = element.upper()
    mapping = {
        "H": "HD",
        "C": "C",
        "N": "N",
        "O": "OA",
        "S": "SA",
        "P": "P",
        "F": "F",
        "CL": "Cl",
        "BR": "Br",
        "I": "I",
        "MG": "MG",
        "ZN": "ZN",
        "CA": "Ca",
        "K": "K",
    }
    return mapping.get(element, element)


def parse_sdf_atoms(path: str) -> list[dict]:
    lines = Path(path).read_text(encoding="utf-8", errors="ignore").splitlines()
    if len(lines) < 5:
        raise ValueError(f"Invalid SDF: {path}")
    count_line = lines[3]
    n_atoms = int(count_line[0:3])
    atoms = []
    for index, line in enumerate(lines[4 : 4 + n_atoms], start=1):
        x = float(line[0:10])
        y = float(line[10:20])
        z = float(line[20:30])
        element = line[31:34].strip()
        if element == "H":
            atom_name = f"H{index}"
        else:
            atom_name = f"{element}{index}"
        atoms.append(
            {
                "serial": index,
                "name": atom_name,
                "element": element,
                "x": x,
                "y": y,
                "z": z,
            }
        )
    return atoms


def write_rigid_pdbqt(atoms: list[dict], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    lines = ["ROOT"]
    for atom in atoms:
        atom_type = pdbqt_atom_type(atom["element"])
        lines.append(
            f"ATOM  {atom['serial']:5d} {atom['name']:<4s} LIG A   1    "
            f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}"
            f"  0.00  0.00    {0.0:6.3f} {atom_type:<2s}"
        )
    lines.extend(["ENDROOT", "TORSDOF 0"])
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")


def prepare_receptor() -> tuple[Path, float, float, float]:
    RECEPTOR_DIR.mkdir(parents=True, exist_ok=True)
    lines = PDB_PATH.read_text(encoding="utf-8", errors="ignore").splitlines()
    ligand_xyz = []
    protein_lines = []
    atom_serial = 1
    for line in lines:
        if line.startswith("HETATM") and line[17:20].strip() == "LY4":
            ligand_xyz.append(
                (
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                )
            )
        if not line.startswith("ATOM"):
            continue
        altloc = line[16].strip()
        if altloc not in ("", "A"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        atom_type = pdbqt_atom_type(element, protein=True)
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        protein_lines.append(
            f"ATOM  {atom_serial:5d} {line[12:16]} {line[17:20]} {line[21]}"
            f"{line[22:26]}    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"  0.00  0.00    {0.0:6.3f} {atom_type:<2s}"
        )
        atom_serial += 1
    receptor = RECEPTOR_DIR / "PRKCB_9S9T_receptor.pdbqt"
    receptor.write_text("\n".join(protein_lines) + "\n", encoding="utf-8")
    center = np.mean(np.asarray(ligand_xyz), axis=0)
    return receptor, float(center[0]), float(center[1]), float(center[2])


def dock_ligand(
    item: tuple[str, Path, Path, tuple[float, float, float]],
) -> dict:
    molecule_id, ligand_path, receptor, center = item
    output = DOCK_DIR / f"{molecule_id}_dock.pdbqt"
    log = DOCK_DIR / f"{molecule_id}_dock.log"
    command = [
        str(VINA),
        "--receptor",
        str(receptor),
        "--ligand",
        str(ligand_path),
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
        "5",
        "--energy_range",
        "5",
        "--cpu",
        "1",
        "--seed",
        str(20261128 + sum(ord(char) for char in molecule_id)),
        "--out",
        str(output),
        "--verbosity",
        "0",
    ]
    completed = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=900,
    )
    log.write_text(
        completed.stdout + "\n" + completed.stderr,
        encoding="utf-8",
    )
    affinity = np.nan
    if output.exists():
        for line in output.read_text(
            encoding="utf-8",
            errors="ignore",
        ).splitlines():
            match = re.search(
                r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)",
                line,
            )
            if match:
                affinity = float(match.group(1))
                break
    for line in completed.stdout.splitlines():
        match = re.match(r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)", line)
        if match:
            affinity = float(match.group(2))
            break
    return {
        "active_chembl_id": molecule_id,
        "vina_returncode": completed.returncode,
        "vina_affinity_kcal_mol": affinity,
        "vina_pose_path": str(output) if output.exists() else None,
    }


def main() -> None:
    for directory in (LIGAND_DIR, DOCK_DIR, PUBCHEM_DIR):
        directory.mkdir(parents=True, exist_ok=True)
    if not VINA.exists():
        raise SystemExit(f"Missing Vina executable: {VINA}")
    library = pd.read_csv(ANALOG_LIBRARY).drop_duplicates("active_chembl_id")
    receptor, cx, cy, cz = prepare_receptor()

    jobs = list(
        library[["active_chembl_id", "canonical_smiles"]].itertuples(
            index=False, name=None
        )
    )
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        pubchem_results = list(executor.map(fetch_pubchem_3d, jobs))
    pubchem_lookup = {
        molecule_id: {"pubchem_cid": cid, "sdf_path": sdf}
        for molecule_id, cid, sdf in pubchem_results
    }
    structure_table = pd.DataFrame(
        [
            {"active_chembl_id": molecule_id, **values}
            for molecule_id, values in pubchem_lookup.items()
        ]
    )
    structure_table.to_csv(
        DRUG_DIR / "ruboxistaurin_analog_pubchem_3d.csv",
        index=False,
    )

    ligand_paths = {}
    for _, row in structure_table.iterrows():
        if pd.isna(row["sdf_path"]) or not row["sdf_path"]:
            continue
        atoms = parse_sdf_atoms(str(row["sdf_path"]))
        path = LIGAND_DIR / f"{row['active_chembl_id']}.pdbqt"
        write_rigid_pdbqt(atoms, path)
        ligand_paths[row["active_chembl_id"]] = path

    docking_jobs = [
        (
            molecule_id,
            path,
            receptor,
            (cx, cy, cz),
        )
        for molecule_id, path in ligand_paths.items()
    ]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        docking_results = list(executor.map(dock_ligand, docking_jobs))
    docking = pd.DataFrame(docking_results)
    docking.to_csv(
        DRUG_DIR / "ruboxistaurin_analog_vina_docking.csv",
        index=False,
    )

    audit = {
        "analog_parents": len(library),
        "pubchem_3d_available": int(structure_table["pubchem_cid"].notna().sum()),
        "pdbqt_ligands": len(ligand_paths),
        "docking_success": int(
            docking["vina_returncode"].eq(0).sum()
        ),
        "docking_scored": int(
            docking["vina_affinity_kcal_mol"].notna().sum()
        ),
        "workers": MAX_WORKERS,
        "exhaustiveness": EXHAUSTIVENESS,
        "grid_size_angstrom": GRID_SIZE,
        "all_checks_pass": bool(
            len(ligand_paths) >= 20
            and docking["vina_returncode"].eq(0).sum() >= 10
        ),
    }
    (DRUG_DIR / "ruboxistaurin_analog_docking_audit.json").write_text(
        json.dumps(audit, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
