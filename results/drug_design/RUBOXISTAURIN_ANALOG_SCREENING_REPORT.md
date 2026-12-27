# Ruboxistaurin analog-library screen

## Library

- ChEMBL similarity to ruboxistaurin at >=50%: 42 records.
- Unique parent molecules after salt/deduplication: 39.
- Parents with at least one PKC activity: 30.
- Parents with PRKCB activity: 24.
- PubChem 3D structures available: 39.
- Vina rigid-conformer docking completed successfully: 39/39.
- Top 15 candidates were regenerated with flexible torsion trees and redocked
  successfully with Vina.

The docking box was reduced from 26 to 16 Angstrom around the
ruboxistaurin-bound `9S9T` pocket after contact auditing showed alternate-site
poses in the larger box. After flexible-torsion redocking, ruboxistaurin
retained 18/20 crystal-contacts; `CHEMBL311543` retained 19/20,
`CHEMBL91959` retained 18/20,
`CHEMBL292495` retained 19/20 and `CHEMBL316239` retained 19/20.

## Measured candidates

The highest integrated scores require real PRKCB activity.
The top measured analogues were:

- `CHEMBL91829`: PRKCB pChEMBL 8.33, minimum matched selectivity 47.9-fold, Vina -8.05 kcal/mol, A_measured_lead.
- `CHEMBL311543`: PRKCB pChEMBL 8.30, minimum matched selectivity 33.9-fold, Vina -8.22 kcal/mol, A_measured_lead.
- `CHEMBL91959`: PRKCB pChEMBL 7.62, minimum matched selectivity 66.1-fold, Vina -9.16 kcal/mol, B_measured_followup.
- `CHEMBL315357`: PRKCB pChEMBL 7.42, minimum matched selectivity 46.2-fold, Vina -9.20 kcal/mol, B_measured_followup.
- `CHEMBL292495`: PRKCB pChEMBL 7.55, minimum matched selectivity 15.3-fold, Vina -9.43 kcal/mol, B_measured_followup.
- `CHEMBL316239`: PRKCB pChEMBL 7.48, minimum matched selectivity 27.5-fold, Vina -8.63 kcal/mol, B_measured_followup.
- `CHEMBL419866`: PRKCB pChEMBL 7.36, minimum matched selectivity 30.2-fold, Vina -9.03 kcal/mol, B_measured_followup.
- `CHEMBL340259`: PRKCB pChEMBL 8.22, minimum matched selectivity 10.7-fold, Vina -1.37 kcal/mol, B_measured_followup.

Ruboxistaurin ranks first among measured analogues. The N-demethyl analogue
`CHEMBL311543` ranks second and retains low ADMET-proxy risk. The piperazine
analogue `CHEMBL91959` has stronger selectivity but exceeds the 500 Da
threshold.

## Docking-only opportunities

The following molecules lack usable PRKCB activity and must remain virtual:

- `CHEMBL198514`: similarity 57.7%, Vina -10.92 kcal/mol, MW 409.5, logP 4.74, low ADMET-proxy risk.
- `CHEMBL384535`: similarity 54.3%, Vina -10.21 kcal/mol, MW 489.5, logP 2.44, low ADMET-proxy risk.
- `CHEMBL131035`: similarity 60.4%, Vina -9.90 kcal/mol, MW 441.5, logP 3.21, low ADMET-proxy risk.
- `CHEMBL372117`: similarity 57.7%, Vina -10.26 kcal/mol, MW 437.5, logP 5.52, moderate ADMET-proxy risk.
- `CHEMBL334555`: similarity 50.8%, Vina -9.77 kcal/mol, MW 442.5, logP 2.61, low ADMET-proxy risk.
- `CHEMBL370983`: similarity 57.7%, Vina -9.88 kcal/mol, MW 423.5, logP 5.13, moderate ADMET-proxy risk.
- `CHEMBL95925`: similarity 52.9%, Vina -9.07 kcal/mol, MW 452.6, logP 3.82, low ADMET-proxy risk.
- `CHEMBL381851`: similarity 57.7%, Vina -9.25 kcal/mol, MW 465.6, logP 6.30, moderate ADMET-proxy risk.

The unmeasured molecules with favorable docking scores still require
independent torsion-tree verification before synthesis. Their scores can be
affected by the chosen PubChem conformer, atom typing and charge assignment.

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
| Ruboxistaurin (`CHEMBL91829`) | 0.101 | 0.112 | 66% | 0.078 |
| N-demethyl analogue (`CHEMBL311543`) | 0.104 | 0.122 | 51% | 0.085 |

Ruboxistaurin retained a higher mean fraction of the 20 crystallographic
contact residues than its N-demethyl analogue. This is a favorable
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
2. Advance `CHEMBL311543` as the closest high-activity, low-risk analogue.
3. Consider `CHEMBL91959` only as a selectivity-improvement scaffold because
   of its higher molecular weight.
4. Redock the docking-only candidates with flexible torsion trees and
   multiple conformers before any synthesis decision.
5. Treat the completed 7 ps trajectories as an infrastructure and pose
   stability check. Select compounds for synthesis only after longer
   independent MD replicates and experimental binding or cellular assays.
