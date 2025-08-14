# Allele Frequency Calculator

## Description
Calculates allele frequencies and genotype counts for SNPs in a genotype dataset.

## Input
- `genotypes.tsv` — Genotype matrix.
- `snp_annotation.tsv` (optional) — SNP information.
- Sample subset file (optional)
- Missing value code (default = NA)

## Output
- TSV file with:
  - SNP ID
  - Chromosome
  - Position
  - Counts of each genotype
  - Number of non-missing samples
  - Minor allele frequency (MAF)

## Logic
1. Compute allele counts (0, 1, 2) for each SNP.
2. Calculate MAF per SNP.
3. If fewer than 10 non-missing samples, set MAF = NA.
