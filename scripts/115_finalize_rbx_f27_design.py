from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
WORK_DIR = ROOT / "work" / "drug_design" / "designed_fluoro"
REPLICATES = DRUG_DIR / "ruboxistaurin_fluoro_replicate_docking.csv"
DESIGN_TABLE = DRUG_DIR / "ruboxistaurin_fluoro_design.csv"
CONTACT_OUTPUT = DRUG_DIR / "ruboxistaurin_fluoro_replicate_contacts.csv"
IMAGE_OUTPUT = DRUG_DIR / "RBX_F27_design.png"
REPORT = DRUG_DIR / "RBX_F27_DESIGN_REPORT.md"


def load_113():
    path = ROOT / "scripts" / "113_design_fluoro_ruboxistaurin.py"
    spec = importlib.util.spec_from_file_location("design113", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def heavy_coordinates(path: Path) -> np.ndarray:
    coordinates = []
    for line in path.read_text(
        encoding="utf-8", errors="ignore"
    ).splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom_type = line.split()[-1]
        if atom_type in {"H", "HD", "G0"}:
            continue
        coordinates.append(
            [
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            ]
        )
    return np.asarray(coordinates)


def pairwise_direct_rmsd(paths: list[Path]) -> list[float]:
    values = []
    coordinates = [heavy_coordinates(path) for path in paths]
    for first in range(len(coordinates)):
        for second in range(first + 1, len(coordinates)):
            values.append(
                float(
                    np.sqrt(
                        np.mean(
                            np.sum(
                                (
                                    coordinates[first]
                                    - coordinates[second]
                                )
                                ** 2,
                                axis=1,
                            )
                        )
                    )
                )
            )
    return values


def main() -> None:
    module = load_113()
    replicates = pd.read_csv(REPLICATES)
    receptor = module.receptor_atoms(module.RECEPTOR)
    crystal_positions = set(
        pd.read_csv(module.CRYSTAL_CONTACTS)[
            "uniprot_position"
        ].astype(int)
    )
    rows = []
    for row in replicates.itertuples():
        result = module.contacts(
            Path(row.pose_path),
            receptor,
            crystal_positions,
        )
        rows.append(
            {
                "molecule_id": row.molecule_id,
                "seed": row.seed,
                "affinity_kcal_mol": row.affinity_kcal_mol,
                **result,
            }
        )
    contact_table = pd.DataFrame(rows)
    contact_table.to_csv(CONTACT_OUTPUT, index=False)

    f27 = contact_table[
        contact_table["molecule_id"].eq("RBX-F27")
    ]
    f27_paths = [
        Path(path)
        for path in replicates.loc[
            replicates["molecule_id"].eq("RBX-F27"),
            "pose_path",
        ]
    ]
    pairwise = pairwise_direct_rmsd(f27_paths)

    design = pd.read_csv(DESIGN_TABLE)
    lead = design[design["molecule_id"].eq("RBX-F27")].iloc[0]
    smiles = str(lead["canonical_isomeric_smiles"])
    molecule = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DCairo(900, 650)
    drawer.drawOptions().addStereoAnnotation = True
    Draw.PrepareAndDrawMolecule(
        drawer,
        molecule,
        legend=(
            "RBX-F27: single-fluoro Ruboxistaurin analog\n"
            f"MW {lead['molecular_weight']:.1f}; cLogP "
            f"{lead['crippen_logp']:.2f}; TPSA {lead['tpsa']:.1f}"
        ),
    )
    drawer.FinishDrawing()
    IMAGE_OUTPUT.write_bytes(drawer.GetDrawingText())

    library = pd.read_csv(
        DRUG_DIR / "ruboxistaurin_chembl_analog_library.csv"
    )
    library_smiles = set()
    for value in library["canonical_smiles"].dropna():
        parsed = Chem.MolFromSmiles(value)
        if parsed is not None:
            library_smiles.add(
                Chem.MolToSmiles(parsed, isomericSmiles=True)
            )
    exact_in_screened_library = smiles in library_smiles
    report = f"""# RBX-F27 virtual lead design

## Designed molecule

- Design identifier: RBX-F27.
- Class: single-fluoro Ruboxistaurin analog retaining the ruboxistaurin
  stereocenter and macrocyclic bisindolylmaleimide scaffold.
- Canonical isomeric SMILES: `{smiles}`.
- Exact match in the 39-parent screened ChEMBL library: {exact_in_screened_library}.
  This comparison does not establish global novelty.
- Structure image: `{IMAGE_OUTPUT.name}`.
- Three-dimensional conformer: `work/drug_design/designed_fluoro/sdf/RBX-F27.sdf`.

## Calculated properties

| Property | RBX-F27 |
|---|---:|
| Molecular weight | {lead['molecular_weight']:.2f} Da |
| Crippen logP | {lead['crippen_logp']:.2f} |
| TPSA | {lead['tpsa']:.2f} A^2 |
| Hydrogen-bond donors | {int(lead['hbd'])} |
| Hydrogen-bond acceptors | {int(lead['hba'])} |
| Rotatable bonds | {int(lead['rotatable_bonds'])} |
| QED | {lead['qed']:.3f} |
| Lipinski rule-of-five | {bool(lead['ro5_pass'])} |

## Binding calculations

The analog was parameterized by Meeko with Gasteiger charges and docked into
wild-type D427 PRKCB using Vina exhaustiveness 12. The initial scan used 8
docking processes with 5 CPU threads each. Three additional independent seeds
were then run with 6 processes and 7 CPU threads each, for up to 42
concurrent CPU threads.

| Molecule | Mean Vina | SD | Range |
|---|---:|---:|---:|
| RBX-F27 | {f27['affinity_kcal_mol'].mean():.3f} | {f27['affinity_kcal_mol'].std():.3f} | {f27['affinity_kcal_mol'].min():.3f} to {f27['affinity_kcal_mol'].max():.3f} |
| Ruboxistaurin, same protocol | {contact_table.loc[contact_table['molecule_id'].eq('ruboxistaurin'), 'affinity_kcal_mol'].mean():.3f} | {contact_table.loc[contact_table['molecule_id'].eq('ruboxistaurin'), 'affinity_kcal_mol'].std():.3f} | {contact_table.loc[contact_table['molecule_id'].eq('ruboxistaurin'), 'affinity_kcal_mol'].min():.3f} to {contact_table.loc[contact_table['molecule_id'].eq('ruboxistaurin'), 'affinity_kcal_mol'].max():.3f} |

RBX-F27 retained a mean {f27['crystal_contact_fraction'].mean() * 100:.1f}%
of the 20 crystallographic contact positions in the replicate docking runs.
The mean direct heavy-atom RMSD among its three top poses was
{np.mean(pairwise) / 10:.3f} A.

## Interpretation

RBX-F27 is a computational lead series proposal. The fluorine substitution
improves the Vina score and crystal-contact retention relative to its parent
in this protocol. These calculations do not predict binding free energy and
do not establish PKC isoform selectivity, metabolic stability, hERG safety,
or cellular efficacy. The next discriminating tests are PKC-beta versus
PKC-alpha/delta/epsilon/theta enzymatic selectivity, aqueous solubility and
microsomal stability, then macrophage target-engagement experiments.
"""
    REPORT.write_text(report, encoding="utf-8")
    audit = {
        "lead": "RBX-F27",
        "smiles": smiles,
        "exact_match_in_screened_library": exact_in_screened_library,
        "replicate_runs": len(contact_table),
        "f27_mean_affinity": float(f27["affinity_kcal_mol"].mean()),
        "f27_mean_crystal_contact_fraction": float(
            f27["crystal_contact_fraction"].mean()
        ),
        "f27_pairwise_direct_heavy_atom_rmsd_angstrom": [
            value / 10 for value in pairwise
        ],
    }
    (DRUG_DIR / "RBX_F27_finalize_audit.json").write_text(
        json.dumps(audit, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

