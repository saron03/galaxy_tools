import pandas as pd
import numpy as np
import argparse

def compute_maf(genotypes, missing_value='NA'):
    genotypes = genotypes.replace(missing_value, np.nan).astype(float)
    allele_counts = genotypes.sum(axis=0)  # sum of allele counts per SNP
    n_non_missing = genotypes.notna().sum(axis=0)

    maf = []
    for col in genotypes.columns:
        n = n_non_missing[col]
        if n < 10:
            maf.append(np.nan)
        else:
            freq = allele_counts[col] / (2 * n)
            maf.append(min(freq, 1 - freq))
    return maf, n_non_missing, allele_counts

def main():
    parser = argparse.ArgumentParser(description="Allele Frequency Calculator")
    parser.add_argument("--genotypes", required=True)
    parser.add_argument("--snp_annotation", required=False)
    parser.add_argument("--sample_subset", required=False)
    parser.add_argument("--missing_value", default="NA")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    # Load genotypes
    geno = pd.read_csv(args.genotypes, sep="\t", index_col=0)
    print("Genotype shape:", geno.shape)
    print("First few rows:\n", geno.head())


    # Subset samples if provided
    if args.sample_subset is not None:
        samples = pd.read_csv(args.sample_subset, header=None).iloc[:,0].tolist()
        geno = geno.loc[geno.index.intersection(samples), :]


    # Compute MAF
    maf, n_non_missing, allele_counts = compute_maf(geno, args.missing_value)

    # Build result dataframe
    result = pd.DataFrame({
        "snp_id": geno.columns,
        "n_non_missing": n_non_missing.values,
        "allele_count": allele_counts.values,
        "MAF": maf
    })

    # Add SNP annotation if provided
    if args.snp_annotation:
        annot = pd.read_csv(args.snp_annotation, sep="\t")
        result = result.merge(annot, left_on="snp_id", right_on="snp_id", how="left")

    # Save
    result.to_csv(args.output, sep="\t", index=False)

if __name__ == "__main__":
    main()
