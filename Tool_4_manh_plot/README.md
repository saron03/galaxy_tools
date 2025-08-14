# Manhattan Plot Generator

## Description
Generates a Manhattan plot from association results and identifies top SNP hits.

## Input
- Association results TSV (from Tool 3)
- `snp_annotation.tsv` (optional)
- P-value threshold (default = 5e-8)
- Top N hits (default = 20)

## Output
- Manhattan plot PNG
- Top hits TSV

## Logic
1. Plot `-log10(p-value)` by chromosome and position.
2. Highlight SNPs below the p-value threshold.
3. Output top N SNPs ranked by p-value.
