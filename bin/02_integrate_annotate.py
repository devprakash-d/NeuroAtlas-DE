#!/usr/bin/env python3
"""
Step 3: Filter failed donor (AD6), normalize, run Harmony donor integration,
Leiden clustering, and generate canonical brain/vascular marker diagnostics.
"""
import argparse
import os
import scanpy as sc
import harmonypy as hm
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

sc.settings.verbosity = 1

# Canonical human prefrontal cortex + vascular deconvolution markers
BRAIN_MARKERS = {
    "ExN": ["SLC17A7", "CAMK2A", "SATB2", "SYN3"],
    "InN": ["GAD1", "GAD2", "SLC32A1", "ERBB4"],
    "Ast": ["AQP4", "GFAP", "ALDH1L1", "GJA1"],
    "Oli": ["PLP1", "MBP", "MOBP", "MOG"],
    "OPC": ["VCAN", "PDGFRA", "CSPG4"],
    "Mic": ["CSF1R", "C1QB", "CX3CR1", "P2RY12"],
    "Endo": ["CLDN5", "FLT1", "PECAM1", "VWF"],
    "Peri_SMC": ["PDGFRB", "RGS5", "ACTA2", "MYH11"],
    "Fibro": ["DCN", "LUM", "COL1A1"],
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in-h5ad", required=True)
    parser.add_argument("--out-h5ad", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--min-nuclei-per-donor", type=int, default=200)
    parser.add_argument("--n-hvgs", type=int, default=3000)
    parser.add_argument("--resolution", type=float, default=0.5)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    adata = sc.read_h5ad(args.in_h5ad)
    print(f"Loaded: {adata.n_obs:,} nuclei x {adata.n_vars:,} genes")

    # Drop failed low-retention donors (e.g., AD6 with 21 nuclei)
    donor_counts = adata.obs["donor_id"].value_counts()
    keep_donors = donor_counts[donor_counts >= args.min_nuclei_per_donor].index.tolist()
    dropped = donor_counts[donor_counts < args.min_nuclei_per_donor].to_dict()
    if dropped:
        print(f"Excluding low-quality donor(s) (<{args.min_nuclei_per_donor} nuclei): {dropped}")
    adata = adata[adata.obs["donor_id"].isin(keep_donors)].copy()
    print(f"Retained: {adata.n_obs:,} nuclei across {adata.obs['donor_id'].nunique()} donors")

    # Preserve raw integer counts strictly inside layers['counts']
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    # Normalize & log1p transform
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Batch-aware HVG selection so donor differences don't dominate HVGs
    sc.pp.highly_variable_genes(
        adata, n_top_genes=args.n_hvgs, flavor="seurat",
        batch_key="donor_id", subset=False
    )
    print(f"Selected {adata.var['highly_variable'].sum()} batch-aware HVGs")

    # PCA on HVGs
    sc.tl.pca(adata, n_comps=50, mask_var="highly_variable", svd_solver="arpack")

    # Pre-Harmony UMAP (for before/after batch-correction audit)
    sc.pp.neighbors(adata, n_neighbors=20, n_pcs=30, use_rep="X_pca")
    sc.tl.umap(adata, random_state=42)
    adata.obsm["X_umap_raw"] = adata.obsm["X_umap"].copy()

    # Run Harmony integration on donor_id
    print("Running Harmony integration across donor_id...")
    ho = hm.run_harmony(adata.obsm["X_pca"][:, :30], adata.obs, "donor_id", max_iter_harmony=20, random_state=42)
    adata.obsm["X_pca_harmony"] = ho.Z_corr if ho.Z_corr.shape[0] == adata.n_obs else ho.Z_corr if ho.Z_corr.shape[0] == adata.n_obs else ho.Z_corr.T

    # Post-Harmony neighbors, UMAP & Leiden clustering
    sc.pp.neighbors(adata, n_neighbors=20, n_pcs=30, use_rep="X_pca_harmony")
    sc.tl.umap(adata, random_state=42)
    sc.tl.leiden(adata, resolution=args.resolution, random_state=42, key_added="leiden")
    print(f"Identified {adata.obs['leiden'].nunique()} Leiden clusters at resolution={args.resolution}")

    # Plot 1: Before vs. After Harmony UMAP
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    for row, (rep, title) in enumerate([("X_umap_raw", "Pre-Harmony"), ("X_umap", "Post-Harmony")]):
        adata.obsm["X_tmp"] = adata.obsm[rep]
        sc.pl.embedding(adata, basis="X_tmp", color="condition", ax=axes[row, 0], show=False, title=f"{title} — Condition", frameon=False)
        sc.pl.embedding(adata, basis="X_tmp", color="donor_id", ax=axes[row, 1], show=False, title=f"{title} — Donor ID", frameon=False, legend_loc="none")
    del adata.obsm["X_tmp"]
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "umap_harmony_audit.png"), dpi=180, bbox_inches="tight")
    plt.close()

    # Plot 2: Leiden clusters UMAP
    fig, ax = plt.subplots(figsize=(8, 6.5))
    sc.pl.umap(adata, color="leiden", legend_loc="on data", ax=ax, show=False, title="Post-Harmony Leiden Clusters (res=0.5)", frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "umap_leiden_clusters.png"), dpi=180, bbox_inches="tight")
    plt.close()

    # Plot 3: Canonical marker dot-plot (with vascular subtypes separated)
    present_markers = {
        k: [g for g in genes if g in adata.var_names]
        for k, genes in BRAIN_MARKERS.items()
    }
    present_markers = {k: v for k, v in present_markers.items() if v}
    sc.pl.dotplot(
        adata, var_names=present_markers, groupby="leiden",
        standard_scale="var", show=False,
        title="Canonical Brain & Vascular Marker Expression by Leiden Cluster"
    )
    plt.savefig(os.path.join(args.out_dir, "dotplot_leiden_markers.png"), dpi=180, bbox_inches="tight")
    plt.close()

    # Export cluster composition table (for manual verification)
    comp = adata.obs.groupby(["leiden", "condition"], observed=False).size().unstack(fill_value=0)
    comp["total"] = comp.sum(axis=1)
    comp["pct_AD"] = (100.0 * comp.get("AD", 0) / comp["total"]).round(1)
    comp.to_csv(os.path.join(args.out_dir, "leiden_cluster_summary.csv"))

    adata.write_h5ad(args.out_h5ad, compression="gzip")
    print("Saved clustered atlas and Harmony/marker diagnostic plots.")


if __name__ == "__main__":
    main()
