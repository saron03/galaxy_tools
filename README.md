# GWAS Tool Suite – Galaxy Integration

## Overview
This repository contains **five Galaxy-compatible tools** designed for a synthetic GWAS (Genome-Wide Association Study) workflow.  
The tools operate on genotype, phenotype, and SNP annotation files, performing standard QC, association testing, and visualization steps.

All tools are implemented in **Python 3** with XML wrappers for Galaxy integration.  
They have been tested with the synthetic GWAS dataset generated using `generate_gwas_data.py`.

---

## Tools

### 1. SNP & Sample QC
**Purpose:**  
Filter genotype data based on MAF and missingness thresholds.

**Inputs:**
- `genotypes.tsv` – samples × SNPs genotype calls (0,1,2)
- `snp_annotation.tsv`
- `phenotypes_covariates.tsv` (optional)
- Parameters: MAF threshold, SNP missingness threshold, Sample missingness threshold, Missing value code

**Outputs:**
- Filtered genotypes TSV
- Filtered SNP annotation TSV
- Filtered sample list TSV
- QC report (summary stats)

---

### 2. Allele Frequency Calculator
**Purpose:**  
Compute per-SNP allele counts and MAF.

**Inputs:**
- `genotypes.tsv`
- `snp_annotation.tsv` (optional)
- Sample subset file (optional)
- Missing value code

**Outputs:**
- TSV with: SNP ID, chrom, pos, genotype counts, non-missing count, MAF

---

### 3. Association Test (Logistic Regression)
**Purpose:**  
Perform SNP-by-SNP association testing between genotype and binary phenotype.

**Inputs:**
- `genotypes.tsv`
- `phenotypes_covariates.tsv`
- `snp_annotation.tsv` (optional)
- Covariates (comma-separated)
- Min MAF threshold
- Missing value code

**Outputs:**
- Association results TSV: SNP ID, chrom, pos, beta, SE, z, p-value, MAF

---

### 4. Manhattan Plot Generator
**Purpose:**  
Create a Manhattan plot from association results and output top hits.

**Inputs:**
- Association results TSV (from Tool 3)
- `snp_annotation.tsv` (optional)
- P-value threshold (default 5e-8)
- Top N hits (default 20)

**Outputs:**
- Manhattan plot PNG
- Top hits TSV

---

### 5. Windowed LD Calculator
**Purpose:**  
Compute LD (r²) between SNPs in a genomic window around a focal SNP.

**Inputs:**
- `genotypes.tsv`
- `snp_annotation.tsv`
- Focal SNP ID or chrom + position
- Window size in kb (default 250)
- Min MAF threshold
- Missing value code

**Outputs:**
- LD matrix TSV
- Heatmap PNG

---

## Data Preparation
Before running tools, generate synthetic GWAS-style data:

```bash
python generate_gwas_data.py
````

This will create the `gwas_data` directory containing:

* `genotypes.tsv`
* `phenotypes_covariates.tsv`
* `snp_annotation.tsv`

---

## Requirements

* Python 3.8+
* pandas
* numpy
* scipy
* matplotlib
* statsmodels (for logistic regression)

---

## Running Tools Standalone

Each tool can be run as a standalone Python script before integrating into Galaxy.

Example (Tool 4 – Manhattan Plot Generator):

```bash
python plot.py \
    --assoc_results gwas_data/assoc_results.tsv \
    --snp_annotation gwas_data/snp_annotation.tsv \
    --pval_threshold 5e-8 \
    --top_n 20 \
    --plot_out manhattan.png \
    --hits_out top_hits.tsv
```

---

## Galaxy Integration

Each tool has:

* **XML wrapper** for Galaxy
* **Python script** in `tools/`
* **<help> section** in XML with input format details
* Example outputs in `sample_outputs/`

---

## Outputs & Example Files

Sample outputs for each tool are in the `sample_outputs/` directory, including:

* Filtered datasets
* QC reports
* Allele frequency tables
* Association result tables
* Manhattan plot images
* LD heatmaps

---

## Author

Developed for **GWAS Tool Development – Assignment at iCog Labs** (August 14, 2025).

