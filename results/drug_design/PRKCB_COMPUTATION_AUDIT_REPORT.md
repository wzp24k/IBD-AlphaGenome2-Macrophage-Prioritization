# PRKCB drug-computation audit

Audit date: 2026-12-27

## Errors found and corrected

1. The first flexible PDBQT files were written by a custom SDF converter.
   They retained nonpolar hydrogens and did not use Vina's normal atom-type
   and nonpolar-hydrogen merging rules. All 39 parents were regenerated
   with Meeko 0.9.0 using the Vina preset.
2. The first docking receptor retained the engineered N427 residue from
   PDB 9S9T. The MD receptor had correctly restored wild-type D427. The
   canonical docking receptor is now wild-type D427, prepared with Meeko.
3. Vina orders flexible PDBQT atoms by its torsion tree rather than by SDF
   order. The first MD loader treated line order as atom index. Coordinates
   are now restored by Meeko and matched by molecule graph before OpenFF
   parameterization.
4. Clearing PDBFixer missing residues without breaking the chain created
   an artificial peptide bond of about 1.04 nm across an unresolved loop.
   The five resolved protein fragments are now separate chains. The maximum
   initial covalent bond length in the solvent system is 0.182 nm.
5. RMSD reporters referenced the end-of-NPT state but did not save it.
   Canonical trajectories now save `production_start.pdb` and record its
   path in each summary.
6. The column named `maximum_fold_vs_other_pkc` compared maxima from
   different ChEMBL documents. It is not the matched selectivity metric and
   is renamed as a cross-document descriptive ratio. Matched selectivity is
   calculated only within the same document and assay basis.

## Independent checks

- Meeko/Vina flexible docking: 39/39 successful, nine pose modes each.
- Ruboxistaurin PRKCB pChEMBL from raw records: 8.33.
- Ruboxistaurin minimum matched selectivity: 47.86-fold; median:
  64.72-fold. Both values reproduce the upstream output.
- Each canonical MD trajectory contains five finite-coordinate frames.
- Independent MDTraj recomputation reproduced contact counts and fractions
  exactly. Maximum RMSD differences from reporter values were 0.000013 nm
  for the ligand and 0.000005 nm for protein C-alpha.
- No NaN appears in either corrected MD trajectory or state log.

## Corrected docking result

The canonical drug ranking is
`ruboxistaurin_analog_meeko_integrated_ranking.csv`.

| Candidate | Meeko/Vina kcal/mol | Crystal contacts | Integrated score | Tier |
|---|---:|---:|---:|---|
| CHEMBL91829, ruboxistaurin | -8.398 | 17/20 | 0.860 | A |
| CHEMBL91959 | -8.699 | 17/20 | 0.763 | B |
| CHEMBL311543 | -5.802 | 13/20 | 0.737 | B |
| CHEMBL340259 | -7.037 | 15/20 | 0.691 | B |
| CHEMBL315357 | -7.686 | 15/20 | 0.667 | B |

Ruboxistaurin remains first among measured candidates and is the only Tier A
candidate. CHEMBL311543 is no longer second: its corrected docking score is
2.42 kcal/mol weaker than the superseded custom-PDBQT value.

## Corrected short MD result

| Ligand | Mean ligand RMSD nm | Final nm | Mean crystal contacts | Mean protein C-alpha RMSD nm |
|---|---:|---:|---:|---:|
| Ruboxistaurin | 0.078 | 0.078 | 73% | 0.084 |
| CHEMBL311543 | 0.093 | 0.076 | 67% | 0.090 |

## Remaining scope

The MD calculation is a seven-picosecond infrastructure and pose-retention
pilot, not a thermodynamic-stability calculation. Ligands use Gasteiger
partial charges because AM1-BCC/AmberTools is unavailable in the Windows
environment. The ADMET table is a rule-based descriptor proxy and does not
predict hERG, CYP inhibition, permeability, clearance, or clinical safety.
Longer replicated trajectories with validated ligand charges and
experimental binding remain necessary before synthesis decisions.

