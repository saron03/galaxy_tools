import pandas as pd
import numpy as np
import argparse

def calc_maf(genotypes):
    allele_counts = genotypes.sum(axis=0)
    total_alleles = 2 * genotypes.notna().sum(axis=0)
    freqs = allele_counts / total_alleles
    maf = np.minimum(freqs, 1 - freqs)
    return maf

def calc_missingness(data):
    return data.isna().mean(axis=0)  # fraction missing

def main():
    parser = argparse.ArgumentParser(description="SNP & Sample QC Tool")
    parser.add_argument("--genotypes", required=True)
    parser.add_argument("--snp_annotation", required=True)
    parser.add_argument("--phenotypes_covariates", required=False)
    parser.add_argument("--maf_threshold", type=float, default=0.01)
    parser.add_argument("--snp_missingness_threshold", type=float, default=0.05)
    parser.add_argument("--sample_missingness_threshold", type=float, default=0.1)
    # Galaxy-managed output files
    parser.add_argument("--filtered_genotypes", required=True)
    parser.add_argument("--filtered_snp_annotation", required=True)
    parser.add_argument("--filtered_samples", required=True)
    parser.add_argument("--qc_report", required=True)

    args = parser.parse_args()

    # Load data
    geno = pd.read_csv(args.genotypes, sep="\t", index_col=0)
    snp_annot = pd.read_csv(args.snp_annotation, sep="\t")

    # Calculate missingness
    snp_miss = calc_missingness(geno)
    sample_miss = calc_missingness(geno.T)

    # Calculate MAF
    maf = calc_maf(geno)

    # Filter SNPs
    snps_to_keep = (snp_miss <= args.snp_missingness_threshold) & (maf >= args.maf_threshold)
    geno = geno.loc[:, snps_to_keep]
    snp_annot = snp_annot[snp_annot["snp_id"].isin(geno.columns)]

    # Filter samples
    sample_miss = calc_missingness(geno.T)
    samples_to_keep = sample_miss <= args.sample_missingness_threshold
    geno = geno.loc[samples_to_keep, :]

    # Save outputs directly to Galaxy-managed paths
    geno.to_csv(args.filtered_genotypes, sep="\t")
    snp_annot.to_csv(args.filtered_snp_annotation, sep="\t", index=False)
    pd.DataFrame({"sample_id": geno.index}).to_csv(args.filtered_samples, sep="\t", index=False)

    with open(args.qc_report, "w") as f:
        f.write(f"SNPs after filtering: {geno.shape[1]}\n")
        f.write(f"Samples after filtering: {geno.shape[0]}\n")

if __name__ == "__main__":
    main()
