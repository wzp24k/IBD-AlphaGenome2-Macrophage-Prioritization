from __future__ import annotations

import concurrent.futures
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
WORK = ROOT / "work" / "drug_design" / "designed_fluoro"
RECEPTOR = (
    ROOT / "work" / "drug_design" / "vina_corrected" / "PRKCB_WT.pdbqt"
)
VINA = ROOT / "work" / "drug_design" / "tools" / "vina_1.2.7_win.exe"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"
PDB_PATH = ROOT / "work" / "drug_design" / "9S9T.pdb"
OUTPUT = DRUG_DIR / "ruboxistaurin_fluoro_replicate_docking.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_fluoro_replicate_audit.json"
SEEDS = (20262101, 20262102, 20262103)
CPU_PER_DOCK = 7
MAX_WORKERS = 6


def center() -> tuple[float, float, float]:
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


def affinity(path: Path) -> float:
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            return float(line.split()[3])
    return float("nan")


def dock(item: tuple[str, Path, int]) -> dict:
    molecule_id, ligand, seed = item
    output = WORK / "replicates" / f"{molecule_id}_seed{seed}.pdbqt"
    x, y, z = center()
    result = subprocess.run(
        [
            str(VINA),
            "--receptor",
            str(RECEPTOR),
            "--ligand",
            str(ligand),
            "--center_x",
            f"{x:.3f}",
            "--center_y",
            f"{y:.3f}",
            "--center_z",
            f"{z:.3f}",
            "--size_x",
            "16.0",
            "--size_y",
            "16.0",
            "--size_z",
            "16.0",
            "--exhaustiveness",
            "12",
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
        "seed": seed,
        "returncode": result.returncode,
        "affinity_kcal_mol": (
            affinity(output) if output.exists() else float("nan")
        ),
        "pose_path": str(output) if output.exists() else None,
    }


def main() -> None:
    (WORK / "replicates").mkdir(parents=True, exist_ok=True)
    ligands = {
        "ruboxistaurin": (
            ROOT
            / "work"
            / "drug_design"
            / "vina_corrected"
            / "ligands"
            / "CHEMBL91829.pdbqt"
        ),
        "RBX-F27": WORK / "ligands" / "RBX-F27.pdbqt",
    }
    jobs = [
        (molecule_id, ligand, seed)
        for molecule_id, ligand in ligands.items()
        for seed in SEEDS
    ]
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        results = pd.DataFrame(executor.map(dock, jobs))
    results.to_csv(OUTPUT, index=False)
    summary = (
        results.groupby("molecule_id")["affinity_kcal_mol"]
        .agg(["count", "mean", "std", "min", "max"])
        .reset_index()
    )
    audit = {
        "jobs": len(results),
        "successful": int(results["returncode"].eq(0).sum()),
        "worker_processes": MAX_WORKERS,
        "cpu_per_process": CPU_PER_DOCK,
        "maximum_concurrent_cpu": MAX_WORKERS * CPU_PER_DOCK,
        "identical_protocol": True,
        "summary": summary.to_dict(orient="records"),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(results.to_string(index=False))
    print(summary.to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

