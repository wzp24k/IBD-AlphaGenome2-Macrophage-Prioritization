# RBX-F27 virtual lead design

## Designed molecule

- Design identifier: RBX-F27.
- Class: single-fluoro Ruboxistaurin analog retaining the ruboxistaurin
  stereocenter and macrocyclic bisindolylmaleimide scaffold.
- Canonical isomeric SMILES: `CN(C)C[C@@H]1CCn2cc(c3ccccc32)C2=C(C(=O)NC2=O)c2cn(c3c(F)cccc23)CCO1`.
- Exact match in the 39-parent screened ChEMBL library: False.
  This comparison does not establish global novelty.
- Structure image: `RBX_F27_design.png`.
- Three-dimensional starting conformer:
  `work/drug_design/designed_fluoro/sdf/RBX-F27.sdf`.
- Docked three-dimensional pose: `RBX_F27_docked.sdf`.

## Calculated properties

| Property | RBX-F27 |
|---|---:|
| Molecular weight | 486.55 Da |
| Crippen logP | 3.15 |
| TPSA | 65.12 A^2 |
| Hydrogen-bond donors | 1 |
| Hydrogen-bond acceptors | 6 |
| Rotatable bonds | 2 |
| QED | 0.439 |
| Lipinski rule-of-five | True |

## Binding calculations

The analog was parameterized by Meeko with Gasteiger charges and docked into
wild-type D427 PRKCB using Vina exhaustiveness 12. The initial scan used 8
docking processes with 5 CPU threads each. Three additional independent seeds
were then run with 6 processes and 7 CPU threads each, for up to 42
concurrent CPU threads.

| Molecule | Mean Vina | SD | Range |
|---|---:|---:|---:|
| RBX-F27 | -8.503 | 0.079 | -8.578 to -8.420 |
| Ruboxistaurin, same protocol | -8.013 | 0.680 | -8.468 to -7.232 |

RBX-F27 retained a mean 86.7%
of the 20 crystallographic contact positions in the replicate docking runs.
The mean direct heavy-atom RMSD among its three top poses was
0.084 A.

## Independent short-molecule dynamics

Two independent 7 ps OpenMM pilots were started from the same RBX-F27 pose
with different thermostat/barostat seeds. Each used 1 ps NVT, 1 ps NPT,
5 ps production MD, 55,252 atoms and 22 CPU threads. Both trajectories
completed with finite coordinates and exactly reproduced independent MDTraj
contact calculations.

| Replicate | Mean ligand heavy-atom RMSD nm | Final nm | Mean crystal contact fraction |
|---|---:|---:|---:|
| 1 | 0.089 | 0.103 | 82% |
| 2 | 0.117 | 0.142 | 66% |
| Mean | 0.103 | 0.123 | 74% |

The two RBX-F27 runs retained on average 74% of crystallographic contacts,
comparable to the corrected 5 ps Ruboxistaurin pilot (73%). RBX-F27 ligand
RMSD was higher than the single Ruboxistaurin pilot (0.078 nm). Thus the
replicated docking advantage is clear in the docking protocol, while the
very short MD pilots do not establish superior dynamic stability. Neither
short trajectory can rank binding affinity.

## Interpretation

RBX-F27 is a computational lead series proposal. The fluorine substitution
improves the Vina score and crystal-contact retention relative to its parent
in this protocol. These calculations do not predict binding free energy and
do not establish PKC isoform selectivity, metabolic stability, hERG safety,
or cellular efficacy. The next discriminating tests are PKC-beta versus
PKC-alpha/delta/epsilon/theta enzymatic selectivity, aqueous solubility and
microsomal stability, then macrophage target-engagement experiments.
