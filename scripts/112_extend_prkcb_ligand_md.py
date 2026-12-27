from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openmm import (
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    Platform,
    unit,
)
from openmm.app import (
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

DRUG_DIR = ROOT / "results" / "drug_design"
INPUT_DIR = DRUG_DIR / "md_meeko"
OUTPUT_DIR = DRUG_DIR / "md_meeko_extended"
LIGANDS = ("CHEMBL91829", "CHEMBL311543")


def extend(molecule_id: str, picoseconds: float) -> dict:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    ligand, _, pose_path = md107.load_ligand(molecule_id)
    solvent_pdb = md107.build_solvated_complex(molecule_id, ligand)
    _, modeller, system, positions = md107.build_combined_openmm_system(
        solvent_pdb,
        ligand,
    )
    barostat = MonteCarloBarostat(
        md107.PRESSURE_BAR * unit.bar,
        md107.TEMPERATURE_K * unit.kelvin,
        25,
    )
    barostat.setFrequency(25)
    system.addForce(barostat)
    integrator = LangevinMiddleIntegrator(
        md107.TEMPERATURE_K * unit.kelvin,
        md107.FRICTION_PER_PS / unit.picosecond,
        md107.STEP_SIZE_FS * unit.femtosecond,
    )
    platform = Platform.getPlatformByName("CPU")
    simulation = Simulation(
        modeller.topology,
        system,
        integrator,
        platform,
        {"Threads": str(md107.OPENMM_THREADS)},
    )
    simulation.context.setPositions(positions)
    checkpoint = INPUT_DIR / f"{molecule_id}_final.chk"
    simulation.loadCheckpoint(str(checkpoint))
    start_state = simulation.context.getState(getPositions=True)
    start_pdb = OUTPUT_DIR / f"{molecule_id}_extension_start.pdb"
    with start_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            modeller.topology,
            start_state.getPositions(),
            handle,
            keepIds=False,
        )
    start_time_ps = start_state.getTime().value_in_unit(unit.picosecond)
    steps = int(round(picoseconds * 1000 / md107.STEP_SIZE_FS))
    report_steps = int(
        round(md107.REPORT_PS * 1000 / md107.STEP_SIZE_FS)
    )
    dcd_path = OUTPUT_DIR / f"{molecule_id}_extension.dcd"
    log_path = OUTPUT_DIR / f"{molecule_id}_state.csv"
    metrics_path = OUTPUT_DIR / f"{molecule_id}_structural_metrics.csv"
    final_pdb = OUTPUT_DIR / f"{molecule_id}_final.pdb"
    final_checkpoint = OUTPUT_DIR / f"{molecule_id}_final.chk"

    crystal_ids = set(
        pd.read_csv(md107.CRYSTAL_CONTACTS)["uniprot_position"].astype(
            int
        )
    )
    prepared = PDBFile(str(md107.PREPARED_FRAGMENTED))
    crystal_indices = {
        index
        for index, residue in enumerate(prepared.topology.residues())
        if int(residue.id) in crystal_ids
    }
    metrics = md107.StructuralMetricsReporter(
        modeller.topology,
        start_state.getPositions(asNumpy=True).value_in_unit(
            unit.nanometer
        ),
        metrics_path,
        crystal_indices,
        report_ps=md107.REPORT_PS,
        step_size_fs=md107.STEP_SIZE_FS,
    )
    simulation.reporters.append(
        DCDReporter(str(dcd_path), report_steps)
    )
    simulation.reporters.append(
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
        )
    )
    # StructuralMetricsReporter uses the same report interval as DCD.
    simulation.reporters.append(metrics)
    print(
        f"{molecule_id}: extending from {start_time_ps:.3f} ps "
        f"for {picoseconds:.1f} ps",
        flush=True,
    )
    simulation.step(steps)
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
    simulation.saveCheckpoint(str(final_checkpoint))
    metric_table = pd.read_csv(metrics_path)
    summary = {
        "molecule_id": molecule_id,
        "input_checkpoint": str(checkpoint),
        "output_checkpoint": str(final_checkpoint),
        "ligand_pose_input": str(pose_path),
        "extension_start_pdb": str(start_pdb),
        "extension_start_time_ps": start_time_ps,
        "extension_picoseconds": picoseconds,
        "extension_frames": len(metric_table),
        "n_atoms": int(system.getNumParticles()),
        "threads": md107.OPENMM_THREADS,
        "mean_ligand_heavy_rmsd_nm": float(
            metric_table["ligand_heavy_rmsd_nm"].mean()
        ),
        "final_ligand_heavy_rmsd_nm": float(
            metric_table["ligand_heavy_rmsd_nm"].iloc[-1]
        ),
        "mean_protein_ca_rmsd_nm": float(
            metric_table["protein_ca_rmsd_nm"].mean()
        ),
        "final_protein_ca_rmsd_nm": float(
            metric_table["protein_ca_rmsd_nm"].iloc[-1]
        ),
        "mean_crystal_contact_fraction": float(
            metric_table["crystal_contact_fraction"].mean()
        ),
        "final_crystal_contact_fraction": float(
            metric_table["crystal_contact_fraction"].iloc[-1]
        ),
        "coordinates_finite": bool(
            np.isfinite(
                final_state.getPositions(asNumpy=True).value_in_unit(
                    unit.nanometer
                )
            ).all()
        ),
    }
    summary_path = OUTPUT_DIR / f"{molecule_id}_summary.json"
    summary_path.write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2), flush=True)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ligand",
        choices=LIGANDS,
        required=True,
    )
    parser.add_argument(
        "--picoseconds",
        type=float,
        default=50.0,
    )
    args = parser.parse_args()
    extend(args.ligand, args.picoseconds)


if __name__ == "__main__":
    main()

