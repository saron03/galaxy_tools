import argparse
import numpy as np
import pandas as pd
import statsmodels.api as sm

def parse_covariates(cov_text: str):
    if cov_text is None or cov_text.strip() == "":
        return []
    return [c.strip() for c in cov_text.split(",") if c.strip()]

def compute_maf_from_series(g_col: pd.Series):
    # g_col contains 0/1/2 and NaN
    g_nonmiss = g_col.dropna().astype(float)
    n = g_nonmiss.shape[0]
    if n == 0:
        return np.nan, 0
    allele_count = g_nonmiss.sum()
    freq = allele_count / (2.0 * n)
    maf = min(freq, 1.0 - freq)
    return maf, n

def main():
    ap = argparse.ArgumentParser(description="Per-SNP logistic regression for GWAS")
    ap.add_argument("--genotypes", required=True)
    ap.add_argument("--phenos_covars", required=True)
    ap.add_argument("--snp_annotation", required=False)
    ap.add_argument("--covariates", required=False, default="")
    ap.add_argument("--min_maf", type=float, default=0.01)
    ap.add_argument("--missing_value", default="NA")
    ap.add_argument("--min_non_missing", type=int, default=10)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    covars = parse_covariates(args.covariates)

    # Load genotypes: rows=samples, cols=SNPs; first column is sample IDs
    geno = pd.read_csv(args.genotypes, sep="\t", index_col=0)

    # Replace missing code with NaN and ensure numeric
    geno = geno.replace(args.missing_value, np.nan)

    # Load phenotype/covariates
    pc = pd.read_csv(args.phenos_covars, sep="\t")
    if "sample_id" not in pc.columns or "phenotype" not in pc.columns:
        raise ValueError("phenotypes_covariates file must contain 'sample_id' and 'phenotype' columns.")

    pc = pc.set_index("sample_id")

    # Check covariates exist (if any)
    for c in covars:
        if c not in pc.columns:
            raise ValueError(f"Covariate '{c}' not found in phenotypes_covariates file.")

    # Align samples present in both genotype and phenotype tables
    common_samples = geno.index.intersection(pc.index)
    if len(common_samples) == 0:
        raise ValueError("No overlapping samples between genotypes and phenotypes/covariates.")

    geno = geno.loc[common_samples]
    pc = pc.loc[common_samples]

    results = []

    for snp_id in geno.columns:
        g = pd.to_numeric(geno[snp_id], errors="coerce")
        maf, n_non_missing = compute_maf_from_series(g)

        # Skip by missingness/MAF
        if n_non_missing < args.min_non_missing or pd.isna(maf) or (maf < args.min_maf):
            continue

        # Build analysis dataframe with complete cases
        cols_for_model = ["phenotype"] + covars
        df = pc[cols_for_model].copy()
        df["genotype"] = g

        df = df.dropna(subset=["phenotype", "genotype"] + covars)

        # After dropping missing, re-check sample counts and genotype variance
        if df.shape[0] < args.min_non_missing:
            continue
        if df["genotype"].var(ddof=1) == 0:
            # No variation in genotype after filtering -> cannot estimate
            continue

        # Design matrix
        X = sm.add_constant(df[["genotype"] + covars], has_constant="add")
        y = df["phenotype"].astype(float)

        # Make sure phenotype is binary 0/1
        unique_y = sorted(y.dropna().unique().tolist())
        if not set(unique_y).issubset({0.0, 1.0}):
            raise ValueError("Phenotype must be binary (0/1). Found values: {}".format(unique_y))

        try:
            model = sm.Logit(y, X, missing="raise")
            fit = model.fit(disp=0, maxiter=200)
            # Pull genotype stats
            beta = fit.params.get("genotype", np.nan)
            se = fit.bse.get("genotype", np.nan)
            z = fit.tvalues.get("genotype", np.nan)  # for Logit, tvalues are z-scores
            p = fit.pvalues.get("genotype", np.nan)
        except Exception:
            # If the model fails to converge or separability occurs, skip SNP
            continue

        # Counts
        n = df.shape[0]
        n_cases = int((df["phenotype"] == 1).sum())
        n_controls = n - n_cases

        results.append({
            "snp_id": snp_id,
            "beta": beta,
            "se": se,
            "z": z,
            "p_value": p,
            "maf": maf,
            "n": n,
            "n_cases": n_cases,
            "n_controls": n_controls
        })

    res_df = pd.DataFrame(results)

    # If no SNPs pass filters, still write a header
    if res_df.empty:
        res_df = pd.DataFrame(columns=[
            "snp_id","beta","se","z","p_value","maf","n","n_cases","n_controls"
        ])

    # Optional: merge annotation
    if args.snp_annotation:
        annot = pd.read_csv(args.snp_annotation, sep="\t")
        if "snp_id" in annot.columns:
            res_df = res_df.merge(annot, on="snp_id", how="left")

    # Save
    res_df.to_csv(args.output, sep="\t", index=False)

if __name__ == "__main__":
    main()
