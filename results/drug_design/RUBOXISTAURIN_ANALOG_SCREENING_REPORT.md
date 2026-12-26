# Ruboxistaurin analog-library screen

## Library

- ChEMBL similarity to ruboxistaurin at >=50%: 42 records.
- Unique parent molecules after salt/deduplication: 39.
- Parents with at least one PKC activity: 30.
- Parents with PRKCB activity: 24.
- PubChem 3D structures available: 39.
- Vina rigid-conformer docking completed successfully: 39/39.

## Measured candidates

The highest integrated scores require real PRKCB activity.
The top measured analogues were:

- `CHEMBL91829`: PRKCB pChEMBL 8.33, minimum matched selectivity 47.9-fold, Vina -8.17 kcal/mol, A_measured_lead.
- `CHEMBL311543`: PRKCB pChEMBL 8.30, minimum matched selectivity 33.9-fold, Vina -8.08 kcal/mol, A_measured_lead.
- `CHEMBL91959`: PRKCB pChEMBL 7.62, minimum matched selectivity 66.1-fold, Vina -8.86 kcal/mol, B_measured_followup.
- `CHEMBL292495`: PRKCB pChEMBL 7.55, minimum matched selectivity 15.3-fold, Vina -9.93 kcal/mol, B_measured_followup.
- `CHEMBL316239`: PRKCB pChEMBL 7.48, minimum matched selectivity 27.5-fold, Vina -9.13 kcal/mol, B_measured_followup.
- `CHEMBL315357`: PRKCB pChEMBL 7.42, minimum matched selectivity 46.2-fold, Vina -8.43 kcal/mol, B_measured_followup.
- `CHEMBL340259`: PRKCB pChEMBL 8.22, minimum matched selectivity 10.7-fold, Vina -7.27 kcal/mol, B_measured_followup.
- `CHEMBL419866`: PRKCB pChEMBL 7.36, minimum matched selectivity 30.2-fold, Vina -8.24 kcal/mol, B_measured_followup.

Ruboxistaurin ranks first among measured analogues. The N-demethyl analogue
`CHEMBL311543` ranks second and retains low ADMET-proxy risk. The piperazine
analogue `CHEMBL91959` has stronger selectivity but exceeds the 500 Da
threshold.

## Docking-only opportunities

The following molecules lack usable PRKCB activity and must remain virtual:

- `CHEMBL198514`: similarity 57.7%, Vina -11.01 kcal/mol, MW 409.5, logP 4.74, low ADMET-proxy risk.
- `CHEMBL384535`: similarity 54.3%, Vina -11.75 kcal/mol, MW 489.5, logP 2.44, low ADMET-proxy risk.
- `CHEMBL131035`: similarity 60.4%, Vina -9.88 kcal/mol, MW 441.5, logP 3.21, low ADMET-proxy risk.
- `CHEMBL334555`: similarity 50.8%, Vina -9.77 kcal/mol, MW 442.5, logP 2.61, low ADMET-proxy risk.
- `CHEMBL372117`: similarity 57.7%, Vina -10.39 kcal/mol, MW 437.5, logP 5.52, moderate ADMET-proxy risk.
- `CHEMBL370983`: similarity 57.7%, Vina -9.97 kcal/mol, MW 423.5, logP 5.13, moderate ADMET-proxy risk.
- `CHEMBL26501`: similarity 52.9%, Vina -9.62 kcal/mol, MW 452.6, logP 3.82, low ADMET-proxy risk.
- `CHEMBL95925`: similarity 52.9%, Vina -9.09 kcal/mol, MW 452.6, logP 3.82, low ADMET-proxy risk.

The unmeasured molecules with very favorable rigid-docking scores should
receive flexible redocking before synthesis. Their scores can be affected by
the selected PubChem conformer and by fixing all ligand atoms in one rigid
root.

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
