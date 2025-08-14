# Windowed LD Calculator

## Description
Calculates linkage disequilibrium (LD) for a window around a focal SNP and generates a heatmap.

## Input
- `genotypes.tsv` — Genotype matrix.
- `snp_annotation.tsv` — SNP information.
- Focal SNP ID or chromosome + center position
- Window size in kb (default = 250)
- Minimum MAF (default = 0.01)
- Missing value code

## Output
- LD matrix TSV
- Heatmap PNG

## Logic
1. Select SNPs within the specified window.
2. Compute pairwise r² for selected SNPs.
3. Plot LD heatmap.
