# PRKCB cross-disease causal target validation

## Scope

This audit integrates published experimental perturbation evidence for
PRKCB. The experiments validate target biology, pathway dependence and
pharmacological specificity in macrophage or monocyte disease models. The
IBD lead allele `rs7404003` has not been directly perturbed in IBD
macrophages.

## Mycobacterium avium complex disease

Zheng et al. reported:

- A cis-regulatory lead variant whose risk allele increased PRKCB promoter
  activity and PBMC expression.
- Reduced intracellular M. avium survival and increased phagosomal
  acidification in Prkcb-knockout primary murine macrophages.
- VPS16 knockdown evidence connecting PRKCB to phagosome-lysosome biology.
- Ruboxistaurin efficacy in wild-type macrophages and mice with loss of the
  additional drug effect in Prkcb-knockout contexts.

Source: Zheng R et al. *Cell Reports Medicine*. 2025;6:101923.
doi:10.1016/j.xcrm.2024.101923.

## Rheumatoid arthritis inflammatory monocyte model

Wang et al. reported:

- Effective PRKCB knockdown in TNF-alpha-stimulated human monocytes.
- Reduced CTSL and phosphorylated NF-kB after PRKCB knockdown.
- Partial restoration of phosphorylated NF-kB after CTSL overexpression.

Source: Wang P et al. *Clinical Rheumatology*. 2026;45:7231-7251.
doi:10.1007/s10067-026-08482-4.

## Resulting evidence tier

PRKCB has completed cross-disease causal target validation across primary
macrophage knockout, monocyte knockdown-rescue, pathway perturbation and
genotype-dependent pharmacology. Together with IBD genetic causal inference,
protein-level colocalization, cross-disease SLE target support and
direction-compatible pharmacology, it meets the manuscript's therapeutic
target tier.

The boundary is disease-specific: the tested alleles and diseases differ.
The exact IBD allele remains the final IBD-specific experimental test.

## Machine-readable evidence

- `results/tables/prkcb_external_causal_validation.csv`
- `results/IBD_AlphaGenome2_supplementary_tables.xlsx`
  worksheet `PRKCB_causal_validation`
- `results/prkcb_causal_validation_audit.json`
