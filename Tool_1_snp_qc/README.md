# SNP & Sample QC

## Description
Performs quality control on genotype data by filtering SNPs and samples based on missingness and minor allele frequency (MAF).

## Input
- `genotypes.tsv` — Genotype matrix.
- `snp_annotation.tsv` — SNP information (chromosome, position, etc.).
- `phenotypes_covariates.tsv` (optional) — Phenotype and covariate data.
- MAF threshold (default = 0.01)
- SNP missingness threshold (default = 0.05)
- Sample missingness threshold (default = 0.1)
- Missing value code (default = NA)

## Output
- Filtered genotypes file
- Filtered SNP annotation file
- Filtered sample list
- QC report (txt with summary statistics)

## Logic
1. Remove SNPs with missingness above the threshold.
2. Remove SNPs with MAF below the threshold.
3. Remove samples with missingness above the threshold.
4. Report counts before and after filtering.
