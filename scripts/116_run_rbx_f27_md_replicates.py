from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from meeko import PDBQTMolecule, RDKitMolCreate
from openff.toolkit import Molecule
from openmm import (
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    Platform,
    unit,
)
from openmm.app import (
    CheckpointReporter,
    DCDReporter,
    PDBFile,
    Simulation,
    StateDataReporter,
)


ROOT = Path(__file__).resolve().parents[1]
SCRIPT_107 = ROOT / "scripts" / "107_run_prkcb_ligand_md.py"
spec = importlib.util.spec_from_file_location(
    "prkcb_md107",
    SCRIPT_107,
)
md107 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(md107)

OUTPUT_DIR = ROOT / "results" / "drug_design" / "rbx_f27_md"
POSE = (
    ROOT
    / "work"
    / "drug_design"
    / "designed_fluoro"
    / "replicates"
    / "RBX-F27_seed20262101.pdbqt"
)
MOLECULE_ID = "RBX-F27"
NVT_PS = 1.0
NPT_PS = 1.0
PRODUCTION_PS = 5.0


def load_designed_ligand() -> tuple[Molecule, Path]:
    pdbqt = PDBQTMolecule.from_file(
        str(POSE),
        poses_to_read=0,
    )
    restored = RDKitMolCreate.from_pdbqt_mol(pdbqt)
    if len(restored) != 1:
        raise RuntimeError("Could not restore RBX-F27 pose")
    ligand = Molecule.from_rdkit(
        restored[0],
        allow_undefined_stereo=False,
    )
    ligand.assign_partial_charges("gasteiger")
    return ligand, POSE


def run(replicate: int, random_seed: int) -> dict:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    ligand, pose_path = load_designed_ligand()
    solvent_pdb = md107.build_solvated_complex(
        MOLECULE_ID,
        ligand,
    )
    _, modeller, system, positions = (
        md107.build_combined_openmm_system(
            solvent_pdb,
            ligand,
        )
    )
    barostat = MonteCarloBarostat(
        md107.PRESSURE_BAR * unit.bar,
        md107.TEMPERATURE_K * unit.kelvin,
        25,
    )
    barostat.setRandomNumberSeed(random_seed + 100)
    barostat.setFrequency(0)
    system.addForce(barostat)
    integrator = LangevinMiddleIntegrator(
        md107.TEMPERATURE_K * unit.kelvin,
        md107.FRICTION_PER_PS / unit.picosecond,
        md107.STEP_SIZE_FS * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(random_seed)
    simulation = Simulation(
        modeller.topology,
        system,
        integrator,
        Platform.getPlatformByName("CPU"),
        {"Threads": str(md107.OPENMM_THREADS)},
    )
    simulation.context.setPositions(positions)
    simulation.context.setVelocitiesToTemperature(
        md107.TEMPERATURE_K * unit.kelvin,
        random_seed,
    )
    print(
        f"RBX-F27 replicate {replicate}: minimizing "
        f"{system.getNumParticles()} particles",
        flush=True,
    )
    simulation.minimizeEnergy(
        tolerance=1000 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=500,
    )
    minimum_energy = simulation.context.getState(
        getEnergy=True
    ).getPotentialEnergy()
    nvt_steps = int(NVT_PS * 1000 / md107.STEP_SIZE_FS)
    npt_steps = int(NPT_PS * 1000 / md107.STEP_SIZE_FS)
    production_steps = int(
        PRODUCTION_PS * 1000 / md107.STEP_SIZE_FS
    )
    report_steps = int(
        md107.REPORT_PS * 1000 / md107.STEP_SIZE_FS
    )
    simulation.step(nvt_steps)
    print(
        f"RBX-F27 replicate {replicate}: NVT complete; NPT",
        flush=True,
    )
    barostat.setFrequency(25)
    simulation.step(npt_steps)
    print(
        f"RBX-F27 replicate {replicate}: NPT complete; production",
        flush=True,
    )

    prefix = OUTPUT_DIR / f"rep{replicate}"
    start_pdb = Path(f"{prefix}_production_start.pdb")
    dcd_path = Path(f"{prefix}_production.dcd")
    log_path = Path(f"{prefix}_state.csv")
    metrics_path = Path(f"{prefix}_structural_metrics.csv")
    checkpoint_path = Path(f"{prefix}_final.chk")
    final_pdb = Path(f"{prefix}_final.pdb")
    production_state = simulation.context.getState(getPositions=True)
    with start_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            modeller.topology,
            production_state.getPositions(),
            handle,
            keepIds=False,
        )
    crystal_ids = set(
        pd.read_csv(md107.CRYSTAL_CONTACTS)[
            "uniprot_position"
        ].astype(int)
    )
    prepared = PDBFile(str(md107.PREPARED_FRAGMENTED))
    crystal_indices = {
        index
        for index, residue in enumerate(prepared.topology.residues())
        if int(residue.id) in crystal_ids
    }
    metrics = md107.StructuralMetricsReporter(
        modeller.topology,
        production_state.getPositions(asNumpy=True).value_in_unit(
            unit.nanometer
        ),
        metrics_path,
        crystal_indices,
        report_ps=md107.REPORT_PS,
        step_size_fs=md107.STEP_SIZE_FS,
    )
    simulation.reporters.extend(
        [
            DCDReporter(str(dcd_path), report_steps),
            StateDataReporter(
                str(log_path),
                report_steps,
                step=True,
                time=True,
                potentialEnergy=True,
                kineticEnergy=True,
                temperature=True,
                volume=True,
                speed=True,
                separator=",",
            ),
            CheckpointReporter(str(checkpoint_path), report_steps),
            metrics,
        ]
    )
    simulation.step(production_steps)
    final_state = simulation.context.getState(
        getPositions=True,
        getEnergy=True,
    )
    with final_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            modeller.topology,
            final_state.getPositions(),
            handle,
            keepIds=False,
        )
    table = pd.read_csv(metrics_path)
    final_coordinates = final_state.getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)
    summary = {
        "molecule_id": MOLECULE_ID,
        "replicate": replicate,
        "random_seed": random_seed,
        "threads": md107.OPENMM_THREADS,
        "n_atoms": int(system.getNumParticles()),
        "minimized_potential_energy_kj_mol": float(
            minimum_energy.value_in_unit(unit.kilojoule_per_mole)
        ),
        "nvt_ps": NVT_PS,
        "npt_ps": NPT_PS,
        "production_ps": PRODUCTION_PS,
        "production_start_pdb": str(start_pdb),
        "mean_ligand_heavy_rmsd_nm": float(
            table["ligand_heavy_rmsd_nm"].mean()
        ),
        "final_ligand_heavy_rmsd_nm": float(
            table["ligand_heavy_rmsd_nm"].iloc[-1]
        ),
        "mean_protein_ca_rmsd_nm": float(
            table["protein_ca_rmsd_nm"].mean()
        ),
        "final_protein_ca_rmsd_nm": float(
            table["protein_ca_rmsd_nm"].iloc[-1]
        ),
        "mean_crystal_contact_fraction": float(
            table["crystal_contact_fraction"].mean()
        ),
        "final_crystal_contact_fraction": float(
            table["crystal_contact_fraction"].iloc[-1]
        ),
        "coordinates_finite": bool(np.isfinite(final_coordinates).all()),
    }
    Path(f"{prefix}_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2), flush=True)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--replicate", type=int, choices=(1, 2), required=True)
    args = parser.parse_args()
    seeds = {1: 20263001, 2: 20263002}
    run(args.replicate, seeds[args.replicate])


if __name__ == "__main__":
    main()

