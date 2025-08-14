# Association Test (Logistic Regression)

## Description
Performs SNP-wise logistic regression to test for association with a phenotype, adjusting for covariates.

## Input
- `genotypes.tsv` — Genotype matrix.
- `phenotypes_covariates.tsv` — Phenotype and covariate data.
- `snp_annotation.tsv` (optional) — SNP information.
- Covariates (comma-separated)
- Minimum MAF (default = 0.01)
- Missing value code

## Output
- Association results TSV with columns:
  - SNP ID: Unique identifier for the SNP.
  - Chromosome: Chromosome where the SNP is located.
  - Position: Genomic coordinate of the SNP.
  - Beta: Effect size of the SNP on the phenotype.
  - Standard Error (SE): Uncertainty of the beta estimate.
  - z-score: Beta divided by SE; measures strength of effect.
  - p-value: Probability that the association is due to chance.
  - MAF: Minor allele frequency; proportion of the less common allele.
  
## Logic
1. For each SNP, fit logistic regression: `phenotype ~ genotype + covariates`.
2. Skip SNPs with MAF below the threshold or insufficient samples.
