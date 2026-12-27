from __future__ import annotations

import concurrent.futures
import json
import math
import re
import subprocess
import sys
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT
from importlib import import_module


DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design"
TOOLS_DIR = WORK_DIR / "tools"
VINA = TOOLS_DIR / "vina_1.2.7_win.exe"
PDB_PATH = WORK_DIR / "9S9T.pdb"
PUBLCHEM_LIST = DRUG_DIR / "ruboxistaurin_analog_pubchem_3d.csv"
RANKING = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
RECEPTOR = DRUG_DIR / "PRKCB_9S9T_receptor.pdbqt"
LIGAND_DIR = WORK_DIR / "vina_flexible" / "ligands"
DOCK_DIR = WORK_DIR / "vina_flexible" / "poses"
OUTPUT = DRUG_DIR / "ruboxistaurin_analog_flexible_docking.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_analog_flexible_docking_audit.json"
MAX_WORKERS = 12
GRID_SIZE = 16.0
EXHAUSTIVENESS = 8


def sdf_graph(path: Path) -> tuple[list[dict], list[dict]]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    n_atoms = int(lines[3][0:3])
    n_bonds = int(lines[3][3:6])
    atoms = []
    for index, line in enumerate(lines[4 : 4 + n_atoms], start=1):
        atoms.append(
            {
                "serial": index,
                "x": float(line[0:10]),
                "y": float(line[10:20]),
                "z": float(line[20:30]),
                "element": line[31:34].strip(),
            }
        )
    bonds = []
    start = 4 + n_atoms
    for line in lines[start : start + n_bonds]:
        bonds.append(
            {
                "a": int(line[0:3]),
                "b": int(line[3:6]),
                "order": int(line[6:9]),
            }
        )
    return atoms, bonds


def connected_without(
    adjacency: dict[int, list[int]],
    start: int,
    end: int,
) -> bool:
    queue = deque([start])
    seen = {start}
    while queue:
        node = queue.popleft()
        for neighbor in adjacency[node]:
            if (node == start and neighbor == end) or (
                node == end and neighbor == start
            ):
                continue
            if neighbor == end:
                return True
            if neighbor not in seen:
                seen.add(neighbor)
                queue.append(neighbor)
    return False


def pdbqt_atom_type(element: str, aromatic: bool) -> str:
    element = element.upper()
    if element == "H":
        return "H"
    if element == "C":
        return "A" if aromatic else "C"
    return {
        "N": "N",
        "O": "OA",
        "S": "SA",
        "P": "P",
        "F": "F",
        "CL": "Cl",
        "BR": "Br",
        "I": "I",
    }.get(element, element)


def build_flexible_pdbqt(path: Path, output: Path) -> tuple[int, int]:
    atoms, bonds = sdf_graph(path)
    n_atoms = len(atoms)
    adjacency: dict[int, list[int]] = defaultdict(list)
    bond_orders: dict[tuple[int, int], int] = {}
    aromatic_atoms = {atom["serial"] for atom in atoms if atom["element"].upper() == "C"}
    aromatic_atoms.clear()
    for bond in bonds:
        a, b, order = bond["a"], bond["b"], bond["order"]
        adjacency[a].append(b)
        adjacency[b].append(a)
        bond_orders[(min(a, b), max(a, b))] = order
        if order == 4:
            aromatic_atoms.update((a, b))
    ring_bonds = set()
    for bond in bonds:
        a, b = bond["a"], bond["b"]
        if connected_without(adjacency, a, b):
            ring_bonds.add((min(a, b), max(a, b)))
    rotatable = []
    for bond in bonds:
        a, b, order = bond["a"], bond["b"], bond["order"]
        pair = (min(a, b), max(a, b))
        if order != 1 or pair in ring_bonds:
            continue
        atom_a, atom_b = atoms[a - 1], atoms[b - 1]
        if atom_a["element"].upper() == "H" or atom_b["element"].upper() == "H":
            continue
        if len(adjacency[a]) <= 1 or len(adjacency[b]) <= 1:
            continue
        # Freeze amide-like C-N bonds.
        neighbors_a = {(min(a, n), max(a, n)) for n in adjacency[a]}
        neighbors_b = {(min(b, n), max(b, n)) for n in adjacency[b]}
        amide_like = (
            {atom_a["element"].upper(), atom_b["element"].upper()} == {"C", "N"}
            and any(bond_orders.get(edge) == 2 for edge in neighbors_a | neighbors_b)
        )
        if amide_like:
            continue
        rotatable.append((a, b))

    rotatable_set = {(min(a, b), max(a, b)) for a, b in rotatable}
    rigid_adj: dict[int, list[int]] = defaultdict(list)
    for bond in bonds:
        pair = (min(bond["a"], bond["b"]), max(bond["a"], bond["b"]))
        if pair in rotatable_set:
            continue
        rigid_adj[bond["a"]].append(bond["b"])
        rigid_adj[bond["b"]].append(bond["a"])
    component: dict[int, int] = {}
    component_atoms: dict[int, list[int]] = {}
    next_component = 0
    for atom in atoms:
        serial = atom["serial"]
        if serial in component:
            continue
        queue = deque([serial])
        component[serial] = next_component
        members = []
        while queue:
            node = queue.popleft()
            members.append(node)
            for neighbor in rigid_adj[node]:
                if neighbor not in component:
                    component[neighbor] = next_component
                    queue.append(neighbor)
        component_atoms[next_component] = members
        next_component += 1

    fragment_adj: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    for a, b in rotatable:
        ca, cb = component[a], component[b]
        fragment_adj[ca].append((cb, a, b))
        fragment_adj[cb].append((ca, b, a))
    root = max(component_atoms, key=lambda key: len(component_atoms[key]))
    heavy_transforms = 10
    atom_types = {
        atom["serial"]: pdbqt_atom_type(
            atom["element"],
            atom["serial"] in aromatic_atoms,
        )
        for atom in atoms
    }

    lines = ["ROOT"]
    child_fragments: dict[int, list[tuple[int, int, int]]] = defaultdict(list)
    def build_children(parent: int, visited: set[int]) -> None:
        for child, parent_atom, child_atom in fragment_adj[parent]:
            if child in visited:
                continue
            child_fragments[parent].append((child, parent_atom, child_atom))
            visited.add(child)
            build_children(child, visited)

    visited = {root}
    build_children(root, visited)
    for serial in component_atoms[root]:
        atom = atoms[serial - 1]
        lines.append(format_atom(atom, atom_types[serial]))
    lines.append("ENDROOT")
    remaining_branches = 0

    def write_branch(parent: int, child: int, parent_atom: int, child_atom: int) -> None:
        nonlocal remaining_branches
        lines.append(f"BRANCH {parent_atom:4d} {child_atom:4d}")
        for serial in component_atoms[child]:
            atom = atoms[serial - 1]
            lines.append(format_atom(atom, atom_types[serial]))
        for grandchild, a, b in child_fragments[child]:
            write_branch(child, grandchild, a, b)
        lines.append(f"ENDBRANCH {parent_atom:4d} {child_atom:4d}")
        remaining_branches += 1

    for child, parent_atom, child_atom in child_fragments[root]:
        write_branch(root, child, parent_atom, child_atom)
    lines.append(f"TORSDOF {remaining_branches}")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return n_atoms, remaining_branches


def format_atom(atom: dict, atom_type: str) -> str:
    element = atom["element"]
    name = f"{element}{atom['serial']}"
    return (
        f"ATOM  {atom['serial']:5d} {name:<4s} LIG A   1    "
        f"{atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}"
        f"  0.00  0.00    {0.0:6.3f} {atom_type:<2s}"
    )


def crystal_center() -> tuple[float, float, float]:
    coords = []
    for line in PDB_PATH.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == "LY4":
            coords.append(
                [
                    float(line[30:38]),
                    float(line[38:46]),
                    float(line[46:54]),
                ]
            )
    center = np.mean(np.asarray(coords), axis=0)
    return float(center[0]), float(center[1]), float(center[2])


def dock(item: tuple[str, Path, Path, Path, tuple[float, float, float]]) -> dict:
    molecule_id, ligand, receptor, rigid_pose, center = item
    out_path = DOCK_DIR / f"{molecule_id}_flex.pdbqt"
    log_path = DOCK_DIR / f"{molecule_id}_flex.log"
    command = [
        str(VINA),
        "--receptor",
        str(receptor),
        "--ligand",
        str(ligand),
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
        "1",
        "--seed",
        str(20261128 + sum(ord(char) for char in molecule_id)),
        "--out",
        str(out_path),
        "--verbosity",
        "0",
    ]
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
        timeout=1200,
    )
    log_path.write_text(result.stdout + "\n" + result.stderr, encoding="utf-8")
    affinity = np.nan
    if out_path.exists():
        for line in out_path.read_text(
            encoding="utf-8", errors="ignore"
        ).splitlines():
            match = re.search(
                r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)",
                line,
            )
            if match:
                affinity = float(match.group(1))
                break
    return {
        "active_chembl_id": molecule_id,
        "vina_returncode": result.returncode,
        "vina_flexible_affinity_kcal_mol": affinity,
        "vina_flexible_pose_path": str(out_path) if out_path.exists() else None,
    }


def main() -> None:
    LIGAND_DIR.mkdir(parents=True, exist_ok=True)
    DOCK_DIR.mkdir(parents=True, exist_ok=True)
    ranking = pd.read_csv(RANKING)
    pubchem = pd.read_csv(PUBLCHEM_LIST)
    top_measured = ranking[ranking["prkcb_max_pchembl"].notna()].head(10)
    top_virtual = ranking[ranking["prkcb_max_pchembl"].isna()].head(5)
    selected = pd.concat([top_measured, top_virtual]).drop_duplicates(
        "active_chembl_id"
    )
    combined = selected.merge(pubchem, on="active_chembl_id", how="left")

    ligand_paths = {}
    torsion_counts = {}
    for _, row in combined.iterrows():
        sdf_path = Path(str(row["sdf_path"]))
        if not sdf_path.exists():
            continue
        ligand_path = LIGAND_DIR / f"{row['active_chembl_id']}.pdbqt"
        _, torsion_count = build_flexible_pdbqt(sdf_path, ligand_path)
        ligand_paths[row["active_chembl_id"]] = ligand_path
        torsion_counts[row["active_chembl_id"]] = torsion_count

    jobs = []
    grid_center = crystal_center()
    for _, row in combined.iterrows():
        molecule_id = row["active_chembl_id"]
        source_pose = (
            ROOT
            / "results"
            / "drug_design"
            / "docking_poses"
            / f"{molecule_id}_dock.pdbqt"
        )
        if not source_pose.exists() or molecule_id not in ligand_paths:
            continue
        jobs.append(
            (
                molecule_id,
                ligand_paths[molecule_id],
                RECEPTOR,
                source_pose,
                grid_center,
            )
        )
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        results = list(executor.map(dock, jobs))
    output = pd.DataFrame(results)
    output["flexible_torsions"] = output["active_chembl_id"].map(
        torsion_counts
    )
    output.to_csv(OUTPUT, index=False)
    audit = {
        "selected_analogs": len(combined),
        "flexible_pdbqt_generated": len(ligand_paths),
        "docking_jobs": len(jobs),
        "docking_success": int(output["vina_returncode"].eq(0).sum()),
        "torsions_min": int(output["flexible_torsions"].min()),
        "torsions_max": int(output["flexible_torsions"].max()),
        "workers": MAX_WORKERS,
        "all_checks_pass": bool(
            len(output) == len(selected)
            and output["vina_returncode"].eq(0).all()
            and output["flexible_torsions"].sum() > 0
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(output.to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
