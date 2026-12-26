# Independent credible-set validation

## Data extraction

Only Open Targets credible-set records were retrieved through the GraphQL API.
No full GWAS download was used.

- Rheumatoid arthritis: Ishigaki 2022 multi-ancestry, 276,020 samples and
  96 credible sets.
- Rheumatoid arthritis replication: FinnGen R12, 331,429 samples and
  41 credible sets.
- Systemic lupus erythematosus: Yin 2021 East Asian, 208,370 samples and
  105 credible sets.
- Coronary artery disease: Aragam 2022 multi-ancestry, 1,378,170 samples
  and 242 credible sets.
- Inflammatory bowel disease external cohort: FinnGen R12 strict IBD,
  500,348 samples and 94 credible sets.

Target-level support required locus-to-gene score >= 0.50 in at least one
credible set. Exact-variant validation required the Top 10 rsID to be in a
95% or 99% credible set.

## Findings

- FinnGen strict IBD recovered `rs7554511` in the 95% credible set and
  assigned INAVA as the top target (L2G = 0.660).
- FinnGen strict IBD contained `rs2143178` in the 95% credible set, but
  assigned the locus primarily to RPL3 (L2G = 0.539). PDGFB received
  L2G = 0.268. This is variant-set overlap, not target-mapping replication.
- Among non-IBD diseases, PRKCB was the only Top 10 target with support.
  One East Asian SLE credible set assigned PRKCB as the top target
  (L2G = 0.714; GWAS P < 0.001).
- No Top 10 lead variant recurred in RA, FinnGen RA, SLE or CAD.
- Top 10 targets were not enriched in RA, FinnGen RA, SLE or CAD
  (all Benjamini-Hochberg FDR = 1.0).

## Interpretation

The new evidence adds one independent exact-variant IBD replication
(INAVA) and one target-specific cross-disease and cross-ancestry anchor
(PRKCB in SLE). It does not support general Top 10 transfer to unrelated
inflammatory or cardiometabolic diseases. The manuscript therefore reports
both results together.

The existing East Asian IBD MR study `GCST90432182` is nested within the
combined multi-ancestry discovery study `GCST90292538`. The manuscript now
describes it as a cross-ancestry subgroup sensitivity analysis rather than
an independent external replication.

## Primary output files

- `results/tables/cross_disease_study_metadata.csv`
- `results/tables/cross_disease_credible_set_targets.csv`
- `results/tables/cross_disease_ibd_target_support.csv`
- `results/tables/cross_disease_top10_support.csv`
- `results/tables/cross_disease_target_enrichment.csv`
- `results/tables/cross_disease_top10_exact_variant_overlap.csv`
- `results/tables/cross_disease_validation_summary.json`
