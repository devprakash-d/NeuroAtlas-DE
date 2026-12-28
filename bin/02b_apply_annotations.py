#!/usr/bin/env python3
"""
Step 3B: Apply verified 7-lineage human prefrontal cortex annotations,
compute donor-level composition, and deconvolve vascular Cluster 16.
"""
import argparse
import os
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

sc.settings.verbosity = 1

# Verified mapping from dotplot_leiden_markers.png (res=0.5)
CLUSTER_MAP = {
    "0": "Oli", "1": "Oli",
    "2": "Ast",
    "3": "ExN", "4": "ExN", "7": "ExN", "10": "ExN", "11": "ExN",
    "12": "ExN", "15": "ExN", "17": "ExN", "18": "ExN", "19": "ExN",
    "5": "OPC",
    "6": "InN", "9": "InN", "13": "InN", "14": "InN",
    "8": "Mic",
    "16": "Vasc",
}

VASC_MARKERS = {
    "Endothelial": ["CLDN5", "FLT1", "PECAM1", "VWF"],
    "Pericyte": ["PDGFRB", "RGS5", "ABCC9"],
    "SMC": ["ACTA2", "MYH11", "TAGLN"],
    "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2"],
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in-h5ad", required=True)
    parser.add_argument("--out-h5ad", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    adata = sc.read_h5ad(args.in_h5ad)

    # 1. Stamp verified 7-lineage cell_type labels
    adata.obs["cell_type"] = adata.obs["leiden"].astype(str).map(CLUSTER_MAP)
    unmapped = adata.obs["cell_type"].isna().sum()
    assert unmapped == 0, f"Found {unmapped} unmapped nuclei!"
    order = ["ExN", "InN", "Oli", "Ast", "OPC", "Mic", "Vasc"]
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cell_type"], categories=order, ordered=True)

    # Export donor x cell_type count matrix (previews pseudobulk power)
    donor_ct = adata.obs.groupby(["donor_id", "condition", "cell_type"], observed=True).size().unstack(fill_value=0)
    donor_ct["Total"] = donor_ct.sum(axis=1)
    donor_ct.to_csv(os.path.join(args.out_dir, "celltype_donor_counts.csv"))
    print("Cell-type totals across 20 donors:")
    print(adata.obs["cell_type"].value_counts())

    # 2. Publication-grade Annotated Atlas UMAP (Cell Type + Condition)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.8))
    sc.pl.umap(adata, color="cell_type", ax=axes[0], show=False, title="GSE157827 Annotated Prefrontal Cortex Atlas (145,963 Nuclei)", frameon=False)
    sc.pl.umap(adata, color="condition", ax=axes[1], show=False, title="Disease Status (11 AD vs. 9 NC Donors)", frameon=False, palette={"NC": "#0ea5e9", "AD": "#ef4444"})
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "umap_annotated_atlas.png"), dpi=200, bbox_inches="tight")
    plt.close()

    # 3. Stacked Barplot of Cell-Type Proportions per Donor
    props = donor_ct[order].div(donor_ct["Total"], axis=0) * 100.0
    props.index = [f"{d} ({c})" for d, c in props.index]
    ax = props.plot(kind="bar", stacked=True, figsize=(12, 4.8), colormap="tab10", width=0.82)
    ax.set_ylabel("Percentage of Nuclei (%)")
    ax.set_xlabel("Donor (Condition)")
    ax.set_title("Per-Donor Brain Cell-Type Composition Across 20 Human PFC Samples")
    ax.legend(title="Lineage", bbox_to_anchor=(1.01, 1), loc="upper left")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "celltype_proportions_by_donor.png"), dpi=200, bbox_inches="tight")
    plt.close()

    # 4. Focused Vascular Deconvolution (Sub-clustering Cluster 16)
    vasc = adata[adata.obs["cell_type"] == "Vasc"].copy()
    print(f"\nSub-clustering Vascular compartment: {vasc.n_obs} nuclei...")
    sc.pp.highly_variable_genes(vasc, n_top_genes=1500, flavor="seurat", subset=False)
    sc.tl.pca(vasc, n_comps=20, mask_var="highly_variable", svd_solver="arpack")
    sc.pp.neighbors(vasc, n_neighbors=15, n_pcs=15)
    sc.tl.umap(vasc, random_state=42)
    sc.tl.leiden(vasc, resolution=0.3, random_state=42, key_added="vasc_subcluster")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    sc.pl.umap(vasc, color="vasc_subcluster", legend_loc="on data", ax=axes[0], show=False, title="Cluster 16 Vascular Sub-Clusters", frameon=False)
    sc.pl.umap(vasc, color="condition", ax=axes[1], show=False, title="Vascular Sub-Clusters by Condition", frameon=False, palette={"NC": "#0ea5e9", "AD": "#ef4444"})
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "umap_vascular_subtypes.png"), dpi=200, bbox_inches="tight")
    plt.close()

    present_vasc = {k: [g for g in v if g in vasc.var_names] for k, v in VASC_MARKERS.items()}
    sc.pl.dotplot(
        vasc, var_names=present_vasc, groupby="vasc_subcluster",
        standard_scale="var", var_group_rotation=0, show=False,
        title="Vascular Compartment Deconvolution (Endothelial vs. Pericyte vs. SMC vs. Fibroblast)"
    )
    plt.savefig(os.path.join(args.out_dir, "dotplot_vascular_deconvolution.png"), dpi=200, bbox_inches="tight")
    plt.close()

    vasc_comp = vasc.obs.groupby(["vasc_subcluster", "condition"], observed=False).size().unstack(fill_value=0)
    vasc_comp["total"] = vasc_comp.sum(axis=1)
    vasc_comp["pct_AD"] = (100.0 * vasc_comp.get("AD", 0) / vasc_comp["total"]).round(1)
    vasc_comp.to_csv(os.path.join(args.out_dir, "vascular_subcluster_summary.csv"))

    # Save annotated full atlas
    adata.write_h5ad(args.out_h5ad, compression="gzip")
    print("Saved annotated atlas ->", args.out_h5ad)


if __name__ == "__main__":
    main()
