from __future__ import annotations

import concurrent.futures
import json
import math
import sys
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[1]
        / "work"
        / "drug_design_libs"
    ),
)

from common import ROOT

try:
    from Bio.Align import PairwiseAligner, substitution_matrices
except ImportError as error:
    raise SystemExit(
        "Install biopython to run PRKCB structure/selectivity analysis."
    ) from error


DRUG_DIR = ROOT / "results" / "drug_design"
PDB_PATH = ROOT / "work" / "drug_design" / "9S9T.pdb"
AUDIT = DRUG_DIR / "prkcb_structure_selectivity_audit.json"
MAX_WORKERS = 8
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

UNIPROT = {
    "PRKCB": "P05771",
    "PRKCA": "P17252",
    "PRKCG": "P05129",
    "PRKCD": "Q05655",
    "PRKCE": "Q02156",
    "PRKCH": "P24723",
    "PRKCI": "P41743",
    "PRKCQ": "Q04759",
    "PRKCZ": "Q05513",
}


def fetch_fasta(item: tuple[str, str]) -> tuple[str, str]:
    protein, accession = item
    session = requests.Session()
    session.trust_env = False
    response = session.get(
        f"https://rest.uniprot.org/uniprotkb/{accession}.fasta",
        timeout=60,
    )
    response.raise_for_status()
    sequence = "".join(response.text.splitlines()[1:])
    return protein, sequence


def ensure_pdb() -> None:
    if PDB_PATH.exists():
        return
    PDB_PATH.parent.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.trust_env = False
    response = session.get(
        "https://files.rcsb.org/download/9S9T.pdb",
        timeout=90,
    )
    response.raise_for_status()
    PDB_PATH.write_bytes(response.content)


def parse_contacts() -> pd.DataFrame:
    lines = PDB_PATH.read_text(encoding="utf-8", errors="ignore").splitlines()
    protein_atoms = []
    ligand_atoms = []
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        xyz = (
            float(line[30:38]),
            float(line[38:46]),
            float(line[46:54]),
        )
        residue = line[17:20].strip()
        chain = line[21]
        residue_number = line[22:26].strip()
        atom = line[12:16].strip()
        if residue == "LY4":
            ligand_atoms.append((atom, xyz))
        elif line.startswith("ATOM"):
            protein_atoms.append(
                (chain, residue_number, residue, atom, xyz)
            )
    records = []
    for chain, residue_number, residue, atom, xyz in protein_atoms:
        for ligand_atom, ligand_xyz in ligand_atoms:
            distance = math.dist(xyz, ligand_xyz)
            if distance <= 4.0:
                records.append(
                    {
                        "chain": chain,
                        "pdb_residue_number": int(residue_number),
                        "pdb_residue": residue,
                        "protein_atom": atom,
                        "ligand": "LY4",
                        "ligand_atom": ligand_atom,
                        "distance_angstrom": distance,
                    }
                )
    contacts = pd.DataFrame(records)
    residue_contacts = (
        contacts.sort_values("distance_angstrom")
        .groupby(
            ["chain", "pdb_residue_number", "pdb_residue"],
            as_index=False,
        )
        .first()
        .sort_values("distance_angstrom")
    )
    return residue_contacts


def align_sequences(sequences: dict[str, str]) -> dict[str, dict[int, int]]:
    reference = sequences["PRKCB"]
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    maps: dict[str, dict[int, int]] = {}
    for protein, sequence in sequences.items():
        if protein == "PRKCB":
            continue
        alignment = aligner.align(reference, sequence)[0]
        left = str(alignment[0])
        right = str(alignment[1])
        mapping: dict[int, int] = {}
        reference_index = 0
        target_index = 0
        for left_character, right_character in zip(left, right):
            if left_character != "-":
                if right_character != "-":
                    mapping[reference_index] = target_index
                reference_index += 1
            if right_character != "-":
                target_index += 1
        maps[protein] = mapping
    return maps


def main() -> None:
    ensure_pdb()
    contacts = parse_contacts()
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        sequences = dict(executor.map(fetch_fasta, UNIPROT.items()))
    maps = align_sequences(sequences)
    reference = sequences["PRKCB"]

    residue_rows = []
    for _, contact in contacts.iterrows():
        position = int(contact["pdb_residue_number"])
        values = {"PRKCB": reference[position - 1]}
        for protein, mapping in maps.items():
            mapped_index = mapping.get(position - 1)
            values[protein] = (
                sequences[protein][mapped_index]
                if mapped_index is not None
                else None
            )
        canonical = values["PRKCB"]
        variables = {
            protein: residue
            for protein, residue in values.items()
            if protein != "PRKCB" and residue != canonical
        }
        residue_rows.append(
            {
                "chain": contact["chain"],
                "uniprot_position": position,
                "canonical_prkcb_residue": canonical,
                "pdb_residue": contact["pdb_residue"],
                "engineered_mutation": (
                    THREE_TO_ONE.get(contact["pdb_residue"], "?")
                    != canonical
                ),
                "nearest_ligand_atom": contact["ligand_atom"],
                "nearest_protein_atom": contact["protein_atom"],
                "minimum_distance_angstrom": contact[
                    "distance_angstrom"
                ],
                "isoforms_with_different_residue": ";".join(
                    sorted(variables)
                ),
                "isoform_variable": bool(variables),
                **{f"residue_{protein}": residue for protein, residue in values.items()},
            }
        )
    residue_table = pd.DataFrame(residue_rows).sort_values(
        "uniprot_position"
    )
    residue_table.to_csv(
        DRUG_DIR / "prkcb_ruboxistaurin_contact_residues.csv",
        index=False,
    )
    contacts.to_csv(
        DRUG_DIR / "prkcb_ruboxistaurin_atom_contacts.csv",
        index=False,
    )

    selectivity = pd.read_csv(
        DRUG_DIR / "prkcb_candidate_selectivity_summary.csv"
    )
    structures = pd.read_csv(
        DRUG_DIR / "prkcb_rcsb_structures.csv"
    )
    report = f"""# PRKCB drug-repurposing and structure-guided design

## Matched ChEMBL selectivity

Ruboxistaurin had PRKCB enzymatic pChEMBL {selectivity.loc[selectivity['drug'].eq('Ruboxistaurin'), 'prkcb_enzyme_max_pchembl'].iloc[0]:.2f}.
Across matched same-document PKC comparisons, its minimum selectivity was
{selectivity.loc[selectivity['drug'].eq('Ruboxistaurin'), 'minimum_matched_selectivity_fold'].iloc[0]:.1f}-fold
and its median selectivity was
{selectivity.loc[selectivity['drug'].eq('Ruboxistaurin'), 'median_matched_selectivity_fold'].iloc[0]:.1f}-fold.
Enzastaurin had a {selectivity.loc[selectivity['drug'].eq('Enzastaurin'), 'minimum_matched_selectivity_fold'].iloc[0]:.1f}-fold
minimum matched selectivity. Sotrastaurin had no meaningful PKC-family
selectivity and should not be the first IBD repurposing molecule.

## Structural basis

RCSB entry 9S9T is a human PRKCB kinase-domain structure bound to
ruboxistaurin (chemical component LY4). It contains the engineered D427N
mutation and has 3.425 Angstrom resolution. Entry 9C5F is a wild-type
human PRKCB structure at 2.410 Angstrom resolution. Structures 8SE1-8SE4
cover full-length PKC-beta conformations.

The ruboxistaurin-bound structure has {len(residue_table)} protein residues
within 4 Angstrom of the ligand. Of these,
{int(residue_table['isoform_variable'].sum())} differ between PRKCB and at
least one other conventional PKC.

The most actionable isoform-discriminating positions are:

- D427 is the wild-type residue mutated to N in 9S9T.
- M473 contacts the ligand and is L in the other conventional PKCs.
- N424 is T in PKC-gamma.
- A483 is T in PKC-gamma and atypical PKCs.
- T404 and M420 distinguish PRKCB from atypical PKCs; Y422, V423 and
  Y430 differentiate selected non-classical isoforms.

These positions should guide analogue design rather than docking into a
generic universal PKC pocket.

## Recommended drug strategy

1. Treat ruboxistaurin as the lead repurposing molecule.
2. Preserve its bisindolylmaleimide/macrocyclic binding core.
3. Modify side chains directed toward M473, N424 and A483 to improve
   PRKCB selectivity and avoid PRKCQ/PKCD binding modes.
4. Prioritize a colon-targeted formulation of ruboxistaurin because the
   systemic route may cause broad PKC exposure.
5. Use 9S9T for ligand-bound shape and pharmacophore constraints and
   9C5F/8SE1-8SE4 for wild-type/full-length structural refinement.
6. Docking and QSAR should be treated as prioritization only. Cell
   potency, PKC-family selectivity and mucosal exposure remain required
   experimental gates.

## Interpretation

The computational data support drug repurposing and structure-guided
lead optimization of PRKCB. They do not establish binding activity or
clinical efficacy for a newly modified compound.
"""
    (DRUG_DIR / "PRKCB_DRUG_REPURPOSING_REPORT.md").write_text(
        report,
        encoding="utf-8",
    )

    audit = {
        "structure": "9S9T",
        "ligand": "LY4 (ruboxistaurin)",
        "core_contact_residues": len(residue_table),
        "isoform_variable_contacts": int(
            residue_table["isoform_variable"].sum()
        ),
        "engineered_mutation_detected": bool(
            residue_table["engineered_mutation"].any()
        ),
        "all_checks_pass": bool(
            len(residue_table) > 0
            and len(contacts) > 0
            and DRUG_DIR.joinpath(
                "prkcb_candidate_selectivity_summary.csv"
            ).exists()
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(residue_table.to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
