#!/usr/bin/env python3
"""
Step 2: Per-sample MAD QC and Scrublet doublet removal for GSE157827 (snRNA-seq).
"""
import argparse
import os
import glob
import numpy as np
import pandas as pd
import scanpy as sc
import scrublet as scr
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import median_abs_deviation


def is_outlier(values, nmads=5):
    med = np.median(values)
    mad = median_abs_deviation(values)
    if mad == 0:
        return np.zeros(len(values), dtype=bool)
    return (values < med - nmads * mad) | (values > med + nmads * mad)


def parse_samples(raw_dir):
    mtx_files = sorted(glob.glob(os.path.join(raw_dir, "*_matrix.mtx.gz")))
    samples = []
    for path in mtx_files:
        prefix = os.path.basename(path).replace("matrix.mtx.gz", "")
        parts = prefix.rstrip("_").split("_")
        gsm_id, donor_id = parts[0], parts[1]
        condition = "AD" if donor_id.startswith("AD") else "NC"
        samples.append((prefix, gsm_id, donor_id, condition))
    return samples


def process_one_sample(raw_dir, prefix, gsm_id, donor_id, condition, mt_cap=5.0):
    adata = sc.read_10x_mtx(raw_dir, prefix=prefix, var_names="gene_symbols", cache=False)
    adata.var_names_make_unique()
    adata.obs_names = [f"{donor_id}_{bc}" for bc in adata.obs_names]
    adata.obs["gsm_id"] = gsm_id
    adata.obs["donor_id"] = donor_id
    adata.obs["condition"] = condition

    n_raw = adata.n_obs
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=True, inplace=True)

    basic_keep = (
        (adata.obs["n_genes_by_counts"] >= 200)
        & (adata.obs["total_counts"] >= 500)
        & (adata.obs["pct_counts_mt"] <= mt_cap)
    )
    mad_outlier = (
        is_outlier(adata.obs["log1p_total_counts"].values, nmads=5)
        | is_outlier(adata.obs["log1p_n_genes_by_counts"].values, nmads=5)
    )

    adata = adata[basic_keep & (~mad_outlier)].copy()
    n_post_qc = adata.n_obs

    if n_post_qc >= 100:
        scrub = scr.Scrublet(adata.X, expected_doublet_rate=0.06)
        doublet_scores, predicted_doublets = scrub.scrub_doublets(verbose=False)
        if predicted_doublets is None:
            predicted_doublets = doublet_scores > 0.25
        adata.obs["doublet_score"] = doublet_scores
        adata.obs["predicted_doublet"] = predicted_doublets.astype(bool)
        adata = adata[~adata.obs["predicted_doublet"]].copy()
    else:
        adata.obs["doublet_score"] = 0.0
        adata.obs["predicted_doublet"] = False

    n_final = adata.n_obs
    stats = {
        "gsm_id": gsm_id,
        "donor_id": donor_id,
        "condition": condition,
        "raw_nuclei": n_raw,
        "post_mad_qc": n_post_qc,
        "post_scrublet": n_final,
        "pct_retained": round(100.0 * n_final / max(n_raw, 1), 2),
        "median_genes": int(np.median(adata.obs["n_genes_by_counts"])) if n_final > 0 else 0,
        "median_umis": int(np.median(adata.obs["total_counts"])) if n_final > 0 else 0,
        "median_pct_mt": round(float(np.median(adata.obs["pct_counts_mt"])), 3) if n_final > 0 else 0.0,
    }
    return adata, stats


def main():
    parser = argparse.ArgumentParser(description="Per-sample MAD QC + Scrublet for GSE157827")
    parser.add_argument("--raw-dir", required=True)
    parser.add_argument("--out-h5ad", required=True)
    parser.add_argument("--out-qc-dir", required=True)
    parser.add_argument("--mt-cap", type=float, default=5.0)
    args = parser.parse_args()

    os.makedirs(args.out_qc_dir, exist_ok=True)
    os.makedirs(os.path.dirname(args.out_h5ad), exist_ok=True)

    samples = parse_samples(args.raw_dir)
    print(f"Found {len(samples)} samples in {args.raw_dir}")

    adatas, summary_rows = [], []
    for prefix, gsm_id, donor_id, condition in samples:
        ad, st = process_one_sample(args.raw_dir, prefix, gsm_id, donor_id, condition, mt_cap=args.mt_cap)
        adatas.append(ad)
        summary_rows.append(st)
        print(f"  {donor_id:5s} ({condition}) | raw={st['raw_nuclei']:6d} -> qc={st['post_mad_qc']:6d} -> final={st['post_scrublet']:6d} ({st['pct_retained']}%)")

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(os.path.join(args.out_qc_dir, "qc_summary.csv"), index=False)

    adata = sc.concat(adatas, join="inner", label=None)
    sc.pp.filter_genes(adata, min_cells=10)
    adata.layers["counts"] = adata.X.copy()

    print(f"\nCombined QC atlas: {adata.n_obs:,} nuclei x {adata.n_vars:,} genes")
    adata.write_h5ad(args.out_h5ad, compression="gzip")

    fig, ax = plt.subplots(figsize=(11, 4.5))
    plot_df = summary_df.melt(
        id_vars=["donor_id", "condition"],
        value_vars=["raw_nuclei", "post_scrublet"],
        var_name="stage",
        value_name="nuclei",
    )
    sns.barplot(data=plot_df, x="donor_id", y="nuclei", hue="stage", ax=ax, palette=["#94a3b8", "#2563eb"])
    ax.set_title("GSE157827 Per-Donor Nucleus Retention (Raw vs. Post-QC + Scrublet)")
    ax.set_xlabel("Donor ID")
    ax.set_ylabel("Number of Nuclei")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_qc_dir, "qc_donor_retention.png"), dpi=200)
    plt.close()

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, col, title in zip(
        axes,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        ["Detected Genes / Nucleus", "Total UMIs / Nucleus", "Mitochondrial % (snRNA-seq)"],
    ):
        sns.violinplot(
            data=adata.obs, x="condition", y=col, hue="condition",
            legend=False, ax=ax, inner="quartile", palette={"NC": "#0ea5e9", "AD": "#ef4444"}
        )
        ax.set_title(title)
        ax.set_xlabel("")
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_qc_dir, "qc_violins_by_condition.png"), dpi=200)
    plt.close()
    print("Saved QC summary table and diagnostic plots.")


if __name__ == "__main__":
    main()
