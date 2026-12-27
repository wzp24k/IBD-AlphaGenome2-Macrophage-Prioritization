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

The OpenMM/OpenFF environment was not available in the current session, and
the dependency installation could not complete reliably. Consequently, no
molecular-dynamics trajectories were generated. The prepared receptor
`9S9T`, ligand structures, docked poses and force-field selection do not
replace a completed equilibration and production run.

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
