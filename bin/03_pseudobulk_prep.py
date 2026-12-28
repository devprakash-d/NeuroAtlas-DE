#!/usr/bin/env python3
"""
Step 4: Aggregate donor-level raw integer pseudobulk counts per cell type for R (DESeq2/edgeR),
compute naive cell-level Wilcoxon DE counts (for pseudoreplication audit),
and create a lightweight stratified test .h5ad for Nextflow/GitHub Actions CI.
"""
import argparse
import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

sc.settings.verbosity = 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in-h5ad", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--test-h5ad", default=None, help="Optional path for tiny CI test .h5ad")
    parser.add_argument("--min-cells", type=int, default=20, help="Min nuclei per donor-celltype pseudobulk")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    adata = sc.read_h5ad(args.in_h5ad)
    assert "counts" in adata.layers, "Missing raw integer counts in adata.layers['counts']!"
    assert "cell_type" in adata.obs, "Missing cell_type annotations!"

    raw_X = adata.layers["counts"]
    genes = adata.var_names.to_list()
    cell_types = adata.obs["cell_type"].cat.categories.to_list()

    pb_summary = []
    naive_rows = []

    for ct in cell_types:
        ct_mask = (adata.obs["cell_type"] == ct).values
        sub_obs = adata.obs.loc[ct_mask]
        sub_raw = raw_X[ct_mask]

        # 1. Aggregate raw integer counts per donor
        counts_dict = {}
        meta_rows = []
        for donor_id, grp in sub_obs.groupby("donor_id", observed=True):
            n_cells = len(grp)
            if n_cells < args.min_cells:
                continue
            idx = np.where(sub_obs["donor_id"].values == donor_id)[0]
            vec = np.asarray(sub_raw[idx].sum(axis=0)).ravel()
            # Ensure strictly non-negative integer counts for DESeq2/edgeR
            vec_int = np.rint(vec).astype(np.int64)
            assert (vec_int >= 0).all(), f"Negative counts detected in {ct}/{donor_id}"
            counts_dict[donor_id] = vec_int
            meta_rows.append({
                "donor_id": donor_id,
                "condition": grp["condition"].iloc[0],
                "cell_type": ct,
                "n_nuclei": int(n_cells),
                "total_umis": int(vec_int.sum()),
            })

        meta_df = pd.DataFrame(meta_rows).sort_values(["condition", "donor_id"])
        counts_df = pd.DataFrame(counts_dict, index=genes)[meta_df["donor_id"].tolist()]

        # Drop genes with zero counts across all retained donors in this cell type
        counts_df = counts_df.loc[counts_df.sum(axis=1) > 0]

        counts_df.to_csv(os.path.join(args.out_dir, f"{ct}_pseudobulk_counts.csv"))
        meta_df.to_csv(os.path.join(args.out_dir, f"{ct}_pseudobulk_metadata.csv"), index=False)

        n_ad = int((meta_df["condition"] == "AD").sum())
        n_nc = int((meta_df["condition"] == "NC").sum())
        pb_summary.append({
            "cell_type": ct,
            "donors_retained": len(meta_df),
            "AD_donors": n_ad,
            "NC_donors": n_nc,
            "genes_nonzero": counts_df.shape[0],
            "median_nuclei_per_donor": int(meta_df["n_nuclei"].median()) if len(meta_df) else 0,
        })

        # 2. Naive cell-level Wilcoxon DE (demonstrates pseudoreplication inflation)
        sub_ad = adata[ct_mask].copy()
        sc.tl.rank_genes_groups(sub_ad, groupby="condition", groups=["AD"], reference="NC", method="wilcoxon")
        res = sc.get.rank_genes_groups_df(sub_ad, group="AD")
        n_sig_p = int((res["pvals_adj"] < 0.05).sum())
        n_sig_lfc = int(((res["pvals_adj"] < 0.05) & (res["logfoldchanges"].abs() > 0.5)).sum())
        naive_rows.append({
            "cell_type": ct,
            "n_nuclei": int(sub_ad.n_obs),
            "naive_wilcoxon_padj05": n_sig_p,
            "naive_wilcoxon_padj05_lfc05": n_sig_lfc,
        })
        print(f"  {ct:4s} | donors={len(meta_df):2d} ({n_ad} AD, {n_nc} NC) | genes={counts_df.shape[0]:5d} | naive DEGs (padj<0.05)={n_sig_p:5d}")

    pd.DataFrame(pb_summary).to_csv(os.path.join(args.out_dir, "pseudobulk_library_summary.csv"), index=False)
    pd.DataFrame(naive_rows).to_csv(os.path.join(args.out_dir, "naive_cell_level_de_summary.csv"), index=False)

    # 3. Create tiny stratified test .h5ad (<3 MB) for Nextflow CI
    if args.test_h5ad:
        os.makedirs(os.path.dirname(args.test_h5ad), exist_ok=True)
        ad_donors = sorted(adata.obs.loc[adata.obs["condition"] == "AD", "donor_id"].unique())[:3]
        nc_donors = sorted(adata.obs.loc[adata.obs["condition"] == "NC", "donor_id"].unique())[:3]
        keep_d = ad_donors + nc_donors
        rng = np.random.default_rng(42)
        keep_idx = []
        for d in keep_d:
            d_idx = np.where(adata.obs["donor_id"].values == d)[0]
            take = min(200, len(d_idx))
            keep_idx.extend(rng.choice(d_idx, size=take, replace=False))
        mini = adata[sorted(keep_idx), :2000].copy()
        mini.X = mini.layers["counts"].copy()
        mini.write_h5ad(args.test_h5ad, compression="gzip")
        size_mb = os.path.getsize(args.test_h5ad) / (1024 * 1024)
        print(f"\nSaved CI test fixture: {args.test_h5ad} ({mini.n_obs} nuclei x {mini.n_vars} genes, {size_mb:.2f} MB)")


if __name__ == "__main__":
    main()
