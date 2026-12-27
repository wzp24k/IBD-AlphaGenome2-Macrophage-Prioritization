# Ruboxistaurin analog-library screen

## Library

- ChEMBL similarity to ruboxistaurin at >=50%: 42 records.
- Unique parent molecules after salt/deduplication: 39.
- Parents with at least one PKC activity: 30.
- Parents with PRKCB activity: 24.
- PubChem 3D structures available: 39.
- Vina rigid-conformer docking completed successfully: 39/39.
- All 39 parents were parameterized by Meeko 0.9.0 using the Vina preset,
  merged nonpolar hydrogens, Gasteiger charges and flexible torsion trees,
  then docked successfully with Vina.

The docking box was reduced from 26 to 16 Angstrom around the
ruboxistaurin-bound `9S9T` pocket after contact auditing showed alternate-site
poses in the larger box. The receptor was prepared with Meeko after restoring
the wild-type D427 residue; this matches the protein used for MD.

The first manual PDBQT conversion retained nonpolar hydrogens and assigned
atom types outside the Vina preparation preset. It also docked to the
engineered N427 receptor. Those scores and poses are retained as audit
history and are superseded. Meeko re-docking completed for 39/39 candidates,
with nine pose modes each.

## Measured candidates

The highest integrated scores require real PRKCB activity.
The top measured analogues were:

- `CHEMBL91829`: PRKCB pChEMBL 8.33, minimum matched selectivity 47.9-fold, Meeko/Vina -8.398 kcal/mol, 17/20 crystal contacts, integrated score 0.860, A_measured_lead.
- `CHEMBL91959`: PRKCB pChEMBL 7.62, minimum matched selectivity 66.1-fold, Meeko/Vina -8.699 kcal/mol, 17/20 contacts, integrated score 0.763, B_measured_followup.
- `CHEMBL311543`: PRKCB pChEMBL 8.30, minimum matched selectivity 33.9-fold, Meeko/Vina -5.802 kcal/mol, 13/20 contacts, integrated score 0.737, B_measured_followup.
- `CHEMBL340259`: PRKCB pChEMBL 8.22, minimum matched selectivity 10.7-fold, Meeko/Vina -7.037 kcal/mol, 15/20 contacts, integrated score 0.691, B_measured_followup.
- `CHEMBL315357`: PRKCB pChEMBL 7.42, minimum matched selectivity 46.2-fold, Meeko/Vina -7.686 kcal/mol, 15/20 contacts, integrated score 0.667, B_measured_followup.
- `CHEMBL292495`: PRKCB pChEMBL 7.55, minimum matched selectivity 15.3-fold, Meeko/Vina -8.398 kcal/mol, 17/20 contacts, integrated score 0.661, B_measured_followup.

Ruboxistaurin remains first among measured analogues and is the only Tier A
candidate. `CHEMBL91959` ranks second but exceeds 500 Da. The N-demethyl
analogue `CHEMBL311543` drops to third because its corrected docking score is
2.4 kcal/mol weaker than the superseded manual-PDBQT value.

## Docking-only opportunities

The following molecules lack usable PRKCB activity and must remain virtual:

- `CHEMBL360847`: Meeko/Vina -8.404 kcal/mol, 18/20 contacts, MW 468.6, logP 3.51, low ADMET-proxy risk.
- `CHEMBL384535`: Meeko/Vina -8.394 kcal/mol, 17/20 contacts, MW 489.5, logP 2.44, low ADMET-proxy risk.
- `CHEMBL198514`: Meeko/Vina -8.406 kcal/mol, 14/20 contacts, MW 409.5, logP 4.74, low ADMET-proxy risk.
- `CHEMBL131035`: Meeko/Vina -7.982 kcal/mol, 17/20 contacts, MW 441.5, logP 3.21, low ADMET-proxy risk.
- `CHEMBL95925`: Meeko/Vina -8.418 kcal/mol, 11/20 contacts, MW 452.6, logP 3.82, low ADMET-proxy risk.
- `CHEMBL26501`: Meeko/Vina -8.356 kcal/mol, 10/20 contacts, MW 452.6, logP 3.82, low ADMET-proxy risk.

All 15 virtual molecules now have directly comparable corrected scores.

## Molecular dynamics status

The isolated OpenMM environment was installed with OpenMM 8.6.1,
OpenFF Toolkit 0.18.0, OpenFF Interchange 0.5.2, RDKit 2026.09.03,
PDBFixer 1.12 and Meeko 0.9.0.

Two 7 ps all-atom pilot trajectories completed for ruboxistaurin
(`CHEMBL91829`) and its N-demethyl analogue (`CHEMBL311543`). Each job used
1 ps NVT, 1 ps NPT and 5 ps production MD. The two jobs ran concurrently with
22 OpenMM CPU threads each. Protein and solvent used Amber14/ff14SB and
TIP3P with ions at 0.15 M; the ligand used OpenFF 2.1.0 with Gasteiger
partial charges. The frozen crystal fragments retained five resolved
segments, and bonds across missing experimental loops were explicitly
removed.

| Ligand | Mean ligand heavy-atom RMSD (nm) | Final ligand RMSD (nm) | Mean crystal-contact retention | Mean protein C-alpha RMSD (nm) |
|---|---:|---:|---:|---:|
| Ruboxistaurin (`CHEMBL91829`) | 0.078 | 0.078 | 73% | 0.084 |
| N-demethyl analogue (`CHEMBL311543`) | 0.093 | 0.076 | 67% | 0.090 |

Ruboxistaurin retained a higher mean fraction of the 20 crystallographic
contact residues than its N-demethyl analogue. Independent MDTraj
recalculation reproduced contacts exactly and all reporter RMSDs within
0.000013 nm. This is a favorable
short-timescale observation, not evidence of thermodynamic stability.
The 5 ps production time is a computational smoke test and cannot replace
100 ns to microsecond unbiased trajectories, replicate seeds,
AM1-BCC/RESP parameterization, free-energy calculations, or experimental
binding measurements. Difference between the two contact-retention values
was not assigned a statistical confidence interval.

## ADMET proxy

ADMET triage uses ChEMBL molecular weight, logP, HBA, HBD, polar surface
area, rotatable bonds and QED. It flags violations of oral drug-like ranges;
it is not a validated hERG, CYP, permeability, clearance or toxicity model.
No compound is advanced solely for a favorable ADMET-proxy class.

## Decision

1. Keep ruboxistaurin as the primary repurposing lead.
2. Consider `CHEMBL91959` only as a selectivity-improvement scaffold because
   of its higher molecular weight.
3. Retain `CHEMBL311543` for biochemical comparison because of its high
   measured activity, but do not prioritize it on docking evidence.
4. Treat the completed 7 ps trajectories as an infrastructure and pose
   stability check. Select compounds for synthesis only after longer
   independent MD replicates and experimental binding or cellular assays.
