import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import argparse
import os

def load_data(assoc_file, annotation_file=None):
    # Load association results
    assoc = pd.read_csv(assoc_file, sep="\t")

    # If annotation file is provided, merge it
    if annotation_file:
        annot = pd.read_csv(annotation_file, sep="\t")
        assoc = assoc.merge(annot, on='snp_id', how='left')

    return assoc

def manhattan_plot(df, pval_col='p_value', chrom_col='chrom', pos_col='pos',
                   threshold=5e-8, top_n=20, plot_file='manhattan.png', hits_file='top_hits.tsv'):
    
    # Force the plot file to have a .png extension to avoid the format error
    plot_file = os.path.splitext(plot_file)[0] + '.png'

    # Remove zero or missing p-values
    df = df[df[pval_col] > 0].copy()
    df['-log10p'] = -np.log10(df[pval_col])

    # Sort by chromosome and position
    df = df.sort_values([chrom_col, pos_col])

    # Create cumulative position for plotting
    chroms = sorted(df[chrom_col].unique(), key=lambda x: int(str(x).replace('chr','')))
    ticks = []
    last_base = 0
    cumulative_pos = []

    for chrom in chroms:
        chrom_df = df[df[chrom_col] == chrom]
        cumulative_pos.extend(chrom_df[pos_col] + last_base)
        ticks.append(last_base + chrom_df[pos_col].median())
        last_base += chrom_df[pos_col].max()

    df['cumulative_pos'] = cumulative_pos

    # Plotting
    plt.figure(figsize=(12,6))
    colors = ['skyblue', 'navy']
    for i, chrom in enumerate(chroms):
        chrom_df = df[df[chrom_col] == chrom]
        plt.scatter(chrom_df['cumulative_pos'], chrom_df['-log10p'],
                    c=colors[i % 2], s=10)

    # Highlight significant hits
    sig_df = df[df[pval_col] < threshold]
    plt.scatter(sig_df['cumulative_pos'], sig_df['-log10p'], c='red', s=20)

    plt.axhline(-np.log10(threshold), color='grey', linestyle='--')
    plt.xticks(ticks, chroms)
    plt.xlabel('Chromosome')
    plt.ylabel('-log10(P-value)')
    plt.title('Manhattan Plot')
    plt.tight_layout()

    # Save plot
    plt.savefig(plot_file, dpi=300)
    plt.close()

    # Output top N hits
    top_hits = df.nsmallest(top_n, pval_col)
    top_hits.to_csv(hits_file, sep="\t", index=False)

def main():
    parser = argparse.ArgumentParser(description="Manhattan Plot Generator for Galaxy")
    parser.add_argument('--assoc_results', required=True, help='Association results TSV')
    parser.add_argument('--snp_annotation', default=None, help='SNP annotation TSV (optional)')
    parser.add_argument('--pval_threshold', type=float, default=5e-8, help='P-value significance threshold')
    parser.add_argument('--top_n', type=int, default=20, help='Top N SNPs to output')
    parser.add_argument('--plot_out', required=True, help='Output PNG file path')
    parser.add_argument('--hits_out', required=True, help='Output top hits TSV file path')

    args = parser.parse_args()
    
    # Debugging print statement - still useful to see what Galaxy sends
    print(f"Plot output filename: {args.plot_out}")

    df = load_data(args.assoc_results, args.snp_annotation)
    print(df.columns.tolist())
    
    # Check if annotation file was provided to determine column names
    if args.snp_annotation:
        chrom_col_name = 'chrom_x'
        pos_col_name = 'pos_x'
    else:
        chrom_col_name = 'chrom'
        pos_col_name = 'pos'

    manhattan_plot(df, chrom_col=chrom_col_name, pos_col=pos_col_name,
                   threshold=args.pval_threshold, top_n=args.top_n,
                   plot_file=args.plot_out, hits_file=args.hits_out)

if __name__ == "__main__":
    main()