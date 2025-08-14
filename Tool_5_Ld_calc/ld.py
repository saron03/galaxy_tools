import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import sys
import os

# Function to calculate r^2 between two SNPs
def calculate_r_squared(snp1, snp2):
    # Assuming genotypes are encoded as 0, 1, 2
    n = len(snp1)
    if n < 2:
        return np.nan

    p1 = np.mean(snp1) / 2
    p2 = np.mean(snp2) / 2
    
    # Calculate D
    d_numerator = np.sum((snp1 - 2*p1) * (snp2 - 2*p2))
    d = d_numerator / (n * 4)

    # Calculate r^2
    try:
        r2 = d**2 / (p1 * (1 - p1) * p2 * (1 - p2))
    except ZeroDivisionError:
        r2 = np.nan
        
    return r2

def main():
    parser = argparse.ArgumentParser(description="Windowed LD Calculator for Galaxy")
    parser.add_argument('--genotypes', required=True, help='Genotype data TSV')
    parser.add_argument('--snp_annotation', required=True, help='SNP annotation TSV')
    parser.add_argument('--output_ld_matrix', required=True, help='Output LD matrix TSV file path')
    parser.add_argument('--output_heatmap', required=True, help='Output Heatmap PNG file path')
    parser.add_argument('--window_size_kb', type=int, default=250, help='Window size in kb')
    parser.add_argument('--min_maf', type=float, default=0.01, help='Minimum Minor Allele Frequency')
    parser.add_argument('--missing_value', default='NA', help='Missing value code')
    parser.add_argument('--focal_snp_id', help='Focal SNP ID (optional)')
    parser.add_argument('--focal_chrom', help='Focal SNP chromosome (optional)')
    parser.add_argument('--focal_pos', type=int, help='Focal SNP position (optional)')

    args = parser.parse_args()

    # Load data
    genotypes_df = pd.read_csv(args.genotypes, sep="\t", index_col=0).T
    snp_annot_df = pd.read_csv(args.snp_annotation, sep="\t", index_col=0)

    # Find focal SNP and define window
    if args.focal_snp_id:
        if args.focal_snp_id not in snp_annot_df.index:
            sys.exit(f"Error: Focal SNP ID '{args.focal_snp_id}' not found in annotation file.")
        focal_snp = snp_annot_df.loc[args.focal_snp_id]
    elif args.focal_chrom and args.focal_pos:
        focal_snp_rows = snp_annot_df[(snp_annot_df['chrom'] == args.focal_chrom) & (snp_annot_df['pos'] == args.focal_pos)]
        if focal_snp_rows.empty:
            sys.exit(f"Error: Focal SNP at {args.focal_chrom}:{args.focal_pos} not found in annotation file.")
        focal_snp = focal_snp_rows.iloc[0]
    else:
        sys.exit("Error: Please specify a focal SNP ID or a chromosome and position.")

    window_size_bp = args.window_size_kb * 1000
    window_start = focal_snp['pos'] - window_size_bp
    window_end = focal_snp['pos'] + window_size_bp
    window_chrom = focal_snp['chrom']

    # Filter SNPs in the window
    snps_in_window = snp_annot_df[
        (snp_annot_df['chrom'] == window_chrom) &
        (snp_annot_df['pos'] >= window_start) &
        (snp_annot_df['pos'] <= window_end)
    ].index.tolist()

    if not snps_in_window:
        sys.exit("No SNPs found within the specified window.")

    # Find common SNPs in both the annotation and genotype files
    common_snps = list(set(snps_in_window) & set(genotypes_df.index))

    if not common_snps:
        sys.exit("No common SNPs found between the specified window and the genotype data.")
    
    snps_in_window = common_snps

    # Convert genotypes to numeric (e.g., 0, 1, 2)
    genotypes_numeric = genotypes_df.loc[snps_in_window].replace(args.missing_value, np.nan).apply(
        lambda col: pd.to_numeric(col, errors='coerce'))

    # Filter by Min MAF
    maf = genotypes_numeric.mean(axis=1) / 2
    valid_snps = maf[(maf >= args.min_maf) & (maf <= 1 - args.min_maf)].index.tolist()

    if not valid_snps:
        sys.exit("No SNPs passed the minimum MAF filter.")

    # Calculate LD matrix
    ld_matrix = pd.DataFrame(index=valid_snps, columns=valid_snps, dtype=float)
    for i, snp1_id in enumerate(valid_snps):
        for j, snp2_id in enumerate(valid_snps):
            if i >= j:
                r2 = calculate_r_squared(genotypes_numeric.loc[snp1_id], genotypes_numeric.loc[snp2_id])
                ld_matrix.loc[snp1_id, snp2_id] = r2
                ld_matrix.loc[snp2_id, snp1_id] = r2

    # Save LD matrix to TSV
    ld_matrix.to_csv(args.output_ld_matrix, sep="\t")

    # Plot heatmap
    plt.figure(figsize=(10, 8))
    sns.heatmap(ld_matrix, cmap="YlGnBu", annot=False, fmt=".2f")
    plt.title(f'LD Heatmap (r^2) for Window around {focal_snp.name}')
    plt.xlabel('SNPs')
    plt.ylabel('SNPs')
    plt.tight_layout()
    
    # Ensure the output filename has a .png extension
    output_filename = os.path.splitext(args.output_heatmap)[0] + '.png'
    plt.savefig(output_filename)
    plt.close()

    # Print the saved location to the standard output
    print(f"Heatmap image saved to: {output_filename}")

if __name__ == "__main__":
    main()