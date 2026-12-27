from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from openff.interchange import Interchange
from openff.toolkit import Molecule, Topology, unit as off_unit
from openff.toolkit.typing.engines.smirnoff import ForceField
from openmm import (
    CMMotionRemover,
    HarmonicAngleForce,
    HarmonicBondForce,
    LangevinMiddleIntegrator,
    MonteCarloBarostat,
    NonbondedForce,
    PeriodicTorsionForce,
    Platform,
    unit,
)
from openmm.app import (
    CheckpointReporter,
    DCDReporter,
    ForceField as OpenMMForceField,
    HBonds,
    Modeller,
    PME,
    PDBFile,
    Simulation,
    StateDataReporter,
)
from meeko import PDBQTMolecule, RDKitMolCreate
from pdbfixer import PDBFixer
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]


DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design"
MD_WORK = WORK_DIR / "md"
MD_RESULTS = DRUG_DIR / "md_meeko"
PDB_PATH = WORK_DIR / "9S9T.pdb"
PREPARED_PROTEIN = WORK_DIR / "PRKCB_9S9T_wildtype_prepared.pdb"
PREPARED_FRAGMENTED = (
    WORK_DIR / "PRKCB_9S9T_wildtype_prepared_fragmented_v2.pdb"
)
SOLVENT_PROTEIN = (
    WORK_DIR / "PRKCB_9S9T_wildtype_solvent_fragmented_v2.pdb"
)
PUBCHEM = DRUG_DIR / "ruboxistaurin_analog_pubchem_3d.csv"
FLEX_DOCKING = DRUG_DIR / "ruboxistaurin_analog_flexible_docking.csv"
MEKEO_DOCKING = DRUG_DIR / "ruboxistaurin_analog_vina_meeko_docking.csv"
CRYSTAL_CONTACTS = DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv"

LIGANDS = {"CHEMBL91829", "CHEMBL311543"}
SOLVENT_PADDING_NM = 0.7
IONIC_STRENGTH_M = 0.15
NVT_PS = 1.0
NPT_PS = 1.0
PRODUCTION_PS = 5.0
REPORT_PS = 1.0
OPENMM_THREADS = 22
TEMPERATURE_K = 300.0
PRESSURE_BAR = 1.0
FRICTION_PER_PS = 1.0
STEP_SIZE_FS = 1.0


def prepare_protein() -> None:
    if PREPARED_FRAGMENTED.exists():
        return
    fixer = PDBFixer(filename=str(PDB_PATH))
    fixer.removeHeterogens(keepWater=False)
    fixer.applyMutations(["ASN-427-ASP"], "A")
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    # PDBFixer reports but does not add missing internal loops when
    # missingResidues is cleared. Preserve the experimental chain fragments
    # and assign a separate chain identifier to each to prevent ForceField
    # from inventing a peptide bond across the unresolved gap.
    from openmm.app import Topology

    positions_nm = np.asarray(
        fixer.positions.value_in_unit(unit.nanometer),
        dtype=float,
    )
    fragmented = Topology()
    old_to_new = {}
    chain_labels = iter("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    previous_chain = None
    previous_residue = None
    current_new_chain = None
    fragment_number = 0
    for chain in fixer.topology.chains():
        for residue in chain.residues():
            if residue.index == 0:
                current_new_chain = fragmented.addChain(
                    id=next(chain_labels)
                )
                fragment_number += 1
            elif chain is not previous_chain:
                current_new_chain = fragmented.addChain(
                    id=next(chain_labels)
                )
                fragment_number += 1
            else:
                previous_c = [
                    atom.index
                    for atom in previous_residue.atoms()
                    if atom.name == "C"
                ]
                current_n = [
                    atom.index
                    for atom in residue.atoms()
                    if atom.name == "N"
                ]
                if previous_c and current_n:
                    distance = float(
                        np.linalg.norm(
                            positions_nm[previous_c[0]]
                            - positions_nm[current_n[0]]
                        )
                    )
                else:
                    distance = math.inf
                if distance > 0.25:
                    current_new_chain = fragmented.addChain(
                        id=next(chain_labels)
                    )
                    fragment_number += 1
            new_residue = fragmented.addResidue(
                residue.name,
                current_new_chain,
                id=residue.id,
                insertionCode=residue.insertionCode,
            )
            for atom in residue.atoms():
                old_to_new[atom] = fragmented.addAtom(
                    atom.name,
                    atom.element,
                    new_residue,
                    id=atom.id,
                )
            previous_chain = chain
            previous_residue = residue
    for first, second in fixer.topology.bonds():
        new_first = old_to_new[first]
        new_second = old_to_new[second]
        if new_first.residue.chain is new_second.residue.chain:
            fragmented.addBond(new_first, new_second)

    with PREPARED_FRAGMENTED.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            fragmented,
            fixer.positions,
            handle,
            keepIds=True,
        )
    terminal_fixer = PDBFixer(filename=str(PREPARED_FRAGMENTED))
    terminal_fixer.findNonstandardResidues()
    terminal_fixer.replaceNonstandardResidues()
    terminal_fixer.findMissingResidues()
    terminal_fixer.missingResidues = {}
    terminal_fixer.findMissingAtoms()
    terminal_fixer.addMissingAtoms()
    terminal_fixer.addMissingHydrogens(7.4)
    with PREPARED_FRAGMENTED.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            terminal_fixer.topology,
            terminal_fixer.positions,
            handle,
            keepIds=True,
        )
    print(
        f"Prepared wild-type PRKCB with {fragment_number} resolved fragments",
        flush=True,
    )


def prepare_solvent() -> None:
    prepare_protein()
    pdb = PDBFile(str(PREPARED_FRAGMENTED))
    modeller = Modeller(pdb.topology, pdb.positions)
    forcefield = OpenMMForceField(
        "amber14-all.xml",
        "amber14/tip3pfb.xml",
    )
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        padding=SOLVENT_PADDING_NM * unit.nanometer,
        positiveIon="Na+",
        negativeIon="Cl-",
        ionicStrength=IONIC_STRENGTH_M * unit.molar,
    )
    with SOLVENT_PROTEIN.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            modeller.topology,
            modeller.positions,
            handle,
            keepIds=False,
        )


def pose_coordinates(path: Path) -> np.ndarray:
    coords_by_original_index: dict[int, list[float]] = {}
    in_model = False
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("MODEL"):
            if in_model:
                break
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM  ", "HETATM")):
            original_index = int(line[6:11])
            if original_index in coords_by_original_index:
                raise RuntimeError(
                    f"Duplicate atom index in docked pose: {path}"
                )
            coords_by_original_index[original_index] = [
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            ]
    expected = set(range(1, len(coords_by_original_index) + 1))
    if set(coords_by_original_index) != expected:
        raise RuntimeError(
            f"Non-contiguous atom indices in docked pose: {path}"
        )
    return np.asarray(
        [
            coords_by_original_index[index]
            for index in range(1, len(coords_by_original_index) + 1)
        ]
    )


def load_ligand(molecule_id: str) -> tuple[Molecule, np.ndarray, Path]:
    pubchem = pd.read_csv(PUBCHEM)
    sdf_path = Path(
        str(
            pubchem.loc[
                pubchem["active_chembl_id"].eq(molecule_id),
                "sdf_path",
            ].iloc[0]
        )
    )
    corrected_poses = sorted(
        (WORK_DIR / "vina_corrected" / "poses").glob(
            f"{molecule_id}_meeko.pdbqt"
        )
    )
    if corrected_poses:
        pose_path = corrected_poses[0]
        pdbqt_molecule = PDBQTMolecule.from_file(
            str(pose_path),
            poses_to_read=0,
        )
        restored = RDKitMolCreate.from_pdbqt_mol(pdbqt_molecule)
        if len(restored) != 1:
            raise RuntimeError(
                f"Expected one Meeko-restored molecule for {molecule_id}"
            )
        rdmol = restored[0]
        coords = rdmol.GetConformer().GetPositions()
    else:
        pose_table = pd.read_csv(FLEX_DOCKING)
        pose_path = Path(
            str(
                pose_table.loc[
                    pose_table["active_chembl_id"].eq(molecule_id),
                    "vina_flexible_pose_path",
                ].iloc[0]
            )
        )
        rdmol = Chem.MolFromMolFile(
            str(sdf_path),
            removeHs=False,
            sanitize=True,
        )
        coords = pose_coordinates(pose_path)
    ligand = Molecule.from_rdkit(rdmol, allow_undefined_stereo=True)
    ligand.assign_partial_charges("gasteiger")
    if len(coords) != ligand.n_atoms:
        raise RuntimeError(
            f"Ligand atom mismatch: {molecule_id} {len(coords)} != {ligand.n_atoms}"
        )
    ligand.conformers[0][:] = coords * off_unit.angstrom
    return ligand, coords, pose_path


def build_solvated_complex(
    molecule_id: str,
    ligand: Molecule,
) -> Path:
    pdb = PDBFile(str(SOLVENT_PROTEIN))
    modeller = Modeller(pdb.topology, pdb.positions)
    n_atoms_before_ligand = modeller.topology.getNumAtoms()
    n_residues_before_ligand = modeller.topology.getNumResidues()
    ligand_topology = ligand.to_topology().to_openmm()
    ligand_positions = ligand.conformers[0].to("nanometer").magnitude
    modeller.add(
        ligand_topology,
        ligand_positions * unit.nanometer,
    )
    positions_nm = np.asarray(
        modeller.positions.value_in_unit(unit.nanometer),
        dtype=float,
    )
    ligand_heavy_indices = [
        n_atoms_before_ligand + index
        for index, atom in enumerate(ligand.atoms)
        if atom.atomic_number > 1
    ]
    ligand_coords = positions_nm[ligand_heavy_indices]
    remove_residues = []
    for residue in modeller.topology.residues():
        if residue.name != "HOH":
            continue
        oxygen_indices = [
            atom.index
            for atom in residue.atoms()
            if atom.element is not None and atom.element.symbol == "O"
        ]
        if not oxygen_indices:
            continue
        oxygen = positions_nm[oxygen_indices[0]]
        if np.min(np.linalg.norm(ligand_coords - oxygen, axis=1)) < 0.28:
            remove_residues.append(residue)
    ligand_residues = [
        residue
        for residue in modeller.topology.residues()
        if residue.index >= n_residues_before_ligand
    ]
    modeller.delete(remove_residues + ligand_residues)

    solvent_without_overlap = (
        MD_WORK / f"{molecule_id}_solvent_without_overlap.pdb"
    )
    with solvent_without_overlap.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            modeller.topology,
            modeller.positions,
            handle,
            keepIds=False,
        )
    return solvent_without_overlap


def kabsch(mobile: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, float]:
    mobile_center = mobile.mean(axis=0)
    reference_center = reference.mean(axis=0)
    mobile_zero = mobile - mobile_center
    reference_zero = reference - reference_center
    covariance = mobile_zero.T @ reference_zero
    u, _, vt = np.linalg.svd(covariance)
    if np.linalg.det(vt.T @ u.T) < 0:
        vt[-1] *= -1
    rotation = vt.T @ u.T
    translation = reference_center - mobile_center @ rotation
    aligned = mobile @ rotation + translation
    rmsd = float(
        np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=1)))
    )
    return rotation, translation, rmsd


class StructuralMetricsReporter:
    def __init__(
        self,
        topology,
        reference_positions_nm: np.ndarray,
        output_path: Path,
        crystal_contact_resids: set[int],
        *,
        report_ps: float,
        step_size_fs: float,
    ):
        self.topology = topology
        self.reference = reference_positions_nm
        self.output_path = output_path
        self.report_ps = report_ps
        self.step_size_fs = step_size_fs
        self.crystal_contact_resids = crystal_contact_resids
        self.protein_ca_indices = []
        self.protein_heavy_indices = []
        self.protein_residue_indices = []
        self.ligand_heavy_indices = []
        for residue in topology.residues():
            if residue.name == "UNK":
                for atom in residue.atoms():
                    if atom.element is not None and atom.element.symbol != "H":
                        self.ligand_heavy_indices.append(atom.index)
                continue
            if residue.name in {"HOH", "NA", "CL", "Na+", "Cl-"}:
                continue
            for atom in residue.atoms():
                if atom.element is not None and atom.element.symbol != "H":
                    self.protein_heavy_indices.append(atom.index)
                    self.protein_residue_indices.append(residue.index)
                if atom.name == "CA":
                    self.protein_ca_indices.append(atom.index)
        ligand_ref = self.reference[self.ligand_heavy_indices]
        protein_ref = self.reference[self.protein_ca_indices]
        distances = np.linalg.norm(
            protein_ref[:, None, :] - ligand_ref[None, :, :],
            axis=2,
        ).min(axis=1)
        self.binding_site_ca_indices = [
            index
            for index, distance in zip(
                self.protein_ca_indices,
                distances,
            )
            if distance <= 1.2
        ]
        self.output_path.write_text(
            "time_ps,ligand_heavy_rmsd_nm,protein_ca_rmsd_nm,"
            "contact_residues,crystal_contact_fraction\n",
            encoding="utf-8",
        )

    def describeNextReport(self, simulation):
        steps = max(1, int(round(self.report_ps / (self.step_size_fs / 1000))))
        return {
            "steps": steps,
            "periodic": False,
            "include": ["positions"],
        }

    def report(self, simulation, state):
        positions = state.getPositions(asNumpy=True).value_in_unit(
            unit.nanometer
        )
        _, _, protein_rmsd = kabsch(
            positions[self.protein_ca_indices],
            self.reference[self.protein_ca_indices],
        )
        rotation, translation, _ = kabsch(
            positions[self.binding_site_ca_indices],
            self.reference[self.binding_site_ca_indices],
        )
        ligand_aligned = (
            positions[self.ligand_heavy_indices] @ rotation + translation
        )
        ligand_rmsd = float(
            np.sqrt(
                np.mean(
                    np.sum(
                        (
                            ligand_aligned
                            - self.reference[self.ligand_heavy_indices]
                        )
                        ** 2,
                        axis=1,
                    )
                )
            )
        )
        ligand_positions = positions[self.ligand_heavy_indices]
        protein_positions = positions[self.protein_heavy_indices]
        distance_matrix = np.linalg.norm(
            protein_positions[:, None, :] - ligand_positions[None, :, :],
            axis=2,
        )
        contact_mask = distance_matrix.min(axis=1) <= 0.4
        contact_resids = {
            residue_index
            for residue_index, keep in zip(
                self.protein_residue_indices, contact_mask
            )
            if keep
        }
        overlap = len(contact_resids & self.crystal_contact_resids)
        fraction = overlap / len(self.crystal_contact_resids)
        time_ps = (
            state.getTime().value_in_unit(unit.picosecond)
        )
        with self.output_path.open("a", encoding="utf-8") as handle:
            handle.write(
                f"{time_ps:.3f},{ligand_rmsd:.6f},{protein_rmsd:.6f},"
                f"{len(contact_resids)},{fraction:.6f}\n"
            )


def build_combined_openmm_system(
    solvent_pdb: Path,
    ligand: Molecule,
) -> tuple[OpenMMForceField, Modeller, object, unit.Quantity]:
    pdb = PDBFile(str(solvent_pdb))
    solvent_forcefield = OpenMMForceField(
        "amber14-all.xml",
        "amber14/tip3pfb.xml",
    )
    system = solvent_forcefield.createSystem(
        pdb.topology,
        nonbondedMethod=PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=HBonds,
        rigidWater=True,
    )
    ligand_interchange = Interchange.from_smirnoff(
        ForceField("openff-2.1.0.offxml"),
        ligand.to_topology(),
        positions=ligand.conformers[0],
        charge_from_molecules=[ligand],
    )
    ligand_system = ligand_interchange.to_openmm_system()
    atom_offset = system.getNumParticles()

    for index in range(ligand_system.getNumParticles()):
        system.addParticle(ligand_system.getParticleMass(index))
    for constraint_index in range(ligand_system.getNumConstraints()):
        first, second, distance = ligand_system.getConstraintParameters(
            constraint_index
        )
        system.addConstraint(
            atom_offset + first,
            atom_offset + second,
            distance,
        )

    protein_forces = {
        type(system.getForce(index)): system.getForce(index)
        for index in range(system.getNumForces())
    }
    for force_index in range(ligand_system.getNumForces()):
        ligand_force = ligand_system.getForce(force_index)
        if isinstance(ligand_force, CMMotionRemover):
            continue
        target = protein_forces.get(type(ligand_force))
        if target is None:
            raise RuntimeError(
                f"Unsupported ligand force: {type(ligand_force).__name__}"
            )
        if isinstance(ligand_force, HarmonicBondForce):
            for index in range(ligand_force.getNumBonds()):
                first, second, length, k = ligand_force.getBondParameters(
                    index
                )
                target.addBond(
                    atom_offset + first,
                    atom_offset + second,
                    length,
                    k,
                )
        elif isinstance(ligand_force, HarmonicAngleForce):
            for index in range(ligand_force.getNumAngles()):
                first, second, third, angle, k = (
                    ligand_force.getAngleParameters(index)
                )
                target.addAngle(
                    atom_offset + first,
                    atom_offset + second,
                    atom_offset + third,
                    angle,
                    k,
                )
        elif isinstance(ligand_force, PeriodicTorsionForce):
            for index in range(ligand_force.getNumTorsions()):
                first, second, third, fourth, periodicity, phase, k = (
                    ligand_force.getTorsionParameters(index)
                )
                target.addTorsion(
                    atom_offset + first,
                    atom_offset + second,
                    atom_offset + third,
                    atom_offset + fourth,
                    periodicity,
                    phase,
                    k,
                )
        elif isinstance(ligand_force, NonbondedForce):
            for index in range(ligand_force.getNumParticles()):
                charge, sigma, epsilon = ligand_force.getParticleParameters(
                    index
                )
                target.addParticle(charge, sigma, epsilon)
            for index in range(ligand_force.getNumExceptions()):
                first, second, charge_product, sigma, epsilon = (
                    ligand_force.getExceptionParameters(index)
                )
                target.addException(
                    atom_offset + first,
                    atom_offset + second,
                    charge_product,
                    sigma,
                    epsilon,
                )
        else:
            raise RuntimeError(
                f"Unsupported ligand force: {type(ligand_force).__name__}"
            )

    modeller = Modeller(pdb.topology, pdb.positions)
    modeller.add(
        ligand.to_topology().to_openmm(),
        ligand.conformers[0].to("nanometer").magnitude * unit.nanometer,
    )
    return solvent_forcefield, modeller, system, modeller.positions


def run_ligand(molecule_id: str) -> dict:
    MD_WORK.mkdir(parents=True, exist_ok=True)
    MD_RESULTS.mkdir(parents=True, exist_ok=True)
    ligand, _, pose_path = load_ligand(molecule_id)
    solvent_pdb = build_solvated_complex(molecule_id, ligand)
    _, modeller, system, positions = build_combined_openmm_system(
        solvent_pdb,
        ligand,
    )
    openmm_topology = modeller.topology
    barostat = MonteCarloBarostat(
        PRESSURE_BAR * unit.bar,
        TEMPERATURE_K * unit.kelvin,
        25,
    )
    barostat.setFrequency(0)
    system.addForce(barostat)
    integrator = LangevinMiddleIntegrator(
        TEMPERATURE_K * unit.kelvin,
        FRICTION_PER_PS / unit.picosecond,
        STEP_SIZE_FS * unit.femtosecond,
    )
    platform = Platform.getPlatformByName("CPU")
    simulation = Simulation(
        openmm_topology,
        system,
        integrator,
        platform,
        {"Threads": str(OPENMM_THREADS)},
    )
    simulation.context.setPositions(positions)
    simulation.context.setVelocitiesToTemperature(
        TEMPERATURE_K * unit.kelvin
    )
    start = time.time()
    print(
        f"{molecule_id}: particles={system.getNumParticles()} "
        f"constraints={system.getNumConstraints()}; minimizing",
        flush=True,
    )
    simulation.minimizeEnergy(
        tolerance=1000 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=500,
    )
    minimum_energy = simulation.context.getState(
        getEnergy=True
    ).getPotentialEnergy()
    print(
        f"{molecule_id}: minimization complete; running NVT",
        flush=True,
    )

    nvt_steps = int(NVT_PS * 1000 / STEP_SIZE_FS)
    npt_steps = int(NPT_PS * 1000 / STEP_SIZE_FS)
    production_steps = int(PRODUCTION_PS * 1000 / STEP_SIZE_FS)
    report_steps = int(REPORT_PS * 1000 / STEP_SIZE_FS)
    simulation.step(nvt_steps)
    print(f"{molecule_id}: NVT complete; running NPT", flush=True)
    barostat.setFrequency(25)
    simulation.step(npt_steps)
    print(
        f"{molecule_id}: NPT complete; running production",
        flush=True,
    )

    dcd_path = MD_RESULTS / f"{molecule_id}_production.dcd"
    log_path = MD_RESULTS / f"{molecule_id}_state.csv"
    metrics_path = MD_RESULTS / f"{molecule_id}_structural_metrics.csv"
    checkpoint_path = MD_RESULTS / f"{molecule_id}_final.chk"
    final_pdb = MD_RESULTS / f"{molecule_id}_final.pdb"
    crystal_contact_ids = set(
        pd.read_csv(CRYSTAL_CONTACTS)["uniprot_position"].astype(int)
    )
    prepared_pdb = PDBFile(str(PREPARED_FRAGMENTED))
    standard_residues = [
        residue
        for residue in prepared_pdb.topology.residues()
        if residue.name not in {"HOH", "NA", "CL", "UNK"}
    ]
    crystal_contact_indices = {
        index
        for index, residue in enumerate(standard_residues)
        if int(residue.id) in crystal_contact_ids
    }
    production_state = simulation.context.getState(getPositions=True)
    production_reference_pdb = (
        MD_RESULTS / f"{molecule_id}_production_start.pdb"
    )
    with production_reference_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            openmm_topology,
            production_state.getPositions(),
            handle,
            keepIds=False,
        )
    production_positions = production_state.getPositions(
        asNumpy=True
    ).value_in_unit(unit.nanometer)
    metrics_reporter = StructuralMetricsReporter(
        openmm_topology,
        production_positions,
        metrics_path,
        crystal_contact_indices,
        report_ps=REPORT_PS,
        step_size_fs=STEP_SIZE_FS,
    )
    simulation.reporters.append(DCDReporter(str(dcd_path), report_steps))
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
    simulation.reporters.append(
        CheckpointReporter(str(checkpoint_path), report_steps)
    )
    simulation.reporters.append(metrics_reporter)
    simulation.step(production_steps)
    elapsed = time.time() - start
    state = simulation.context.getState(
        getPositions=True,
        getEnergy=True,
    )
    with final_pdb.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(
            openmm_topology,
            state.getPositions(),
            handle,
            keepIds=False,
        )
    metrics = pd.read_csv(metrics_path)
    summary = {
        "molecule_id": molecule_id,
        "ligand_pose_input": str(pose_path),
        "solvent_without_overlap_pdb": str(solvent_pdb),
        "n_atoms": int(system.getNumParticles()),
        "n_constraints": int(system.getNumConstraints()),
        "ligand_charge_model": "Gasteiger",
        "forcefield_protein_water": (
            "amber14-all (ff14SB) + tip3pfb"
        ),
        "forcefield_ligand": "openff-2.1.0",
        "rmsd_reference_state": str(production_reference_pdb),
        "minimized_potential_energy_kj_mol": float(
            minimum_energy.value_in_unit(unit.kilojoule_per_mole)
        ),
        "nvt_ps": NVT_PS,
        "npt_ps": NPT_PS,
        "production_ps": PRODUCTION_PS,
        "mean_ligand_heavy_rmsd_nm": float(
            metrics["ligand_heavy_rmsd_nm"].mean()
        ),
        "final_ligand_heavy_rmsd_nm": float(
            metrics["ligand_heavy_rmsd_nm"].iloc[-1]
        ),
        "mean_protein_ca_rmsd_nm": float(
            metrics["protein_ca_rmsd_nm"].mean()
        ),
        "final_protein_ca_rmsd_nm": float(
            metrics["protein_ca_rmsd_nm"].iloc[-1]
        ),
        "mean_crystal_contact_fraction": float(
            metrics["crystal_contact_fraction"].mean()
        ),
        "final_crystal_contact_fraction": float(
            metrics["crystal_contact_fraction"].iloc[-1]
        ),
        "elapsed_seconds": elapsed,
        "threads": OPENMM_THREADS,
    }
    summary_path = MD_RESULTS / f"{molecule_id}_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ligand",
        choices=["prepare-solvent", *sorted(LIGANDS)],
        required=True,
    )
    args = parser.parse_args()
    prepare_protein()
    if args.ligand == "prepare-solvent":
        prepare_solvent()
        print(SOLVENT_PROTEIN)
        return
    prepare_solvent()
    run_ligand(args.ligand)


if __name__ == "__main__":
    main()
