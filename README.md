# NeuroAtlas-DE

<p>
  <img src="https://github.com/devprakash-d/NeuroAtlas-DE/actions/workflows/ci.yml/badge.svg" alt="NeuroAtlas-DE CI">
  <img src="https://img.shields.io/badge/Nextflow-DSL2-23aa62" alt="Nextflow DSL2">
  <img src="https://img.shields.io/badge/Python-scverse%20%7C%20Scanpy-3776AB" alt="Python scverse">
  <img src="https://img.shields.io/badge/R-DESeq2%20%7C%20edgeR%20%7C%20fgsea-276DC3" alt="R Bioconductor">
</p>

**Reproducible Python/R Hybrid Single-Nucleus RNA-Seq Atlas, Donor-Level Pseudobulk Differential Expression & Pathway Interpretation Pipeline in Human Alzheimer's Prefrontal Cortex (`GSE157827`).**

## Pipeline Architecture

```mermaid
flowchart LR
    A["Raw 10x MTX (21 Human PFC Samples)"] --> B["01_qc_preprocess.py (Per-Sample 5-MAD QC + 5% MT Cap + Scrublet)"]
    B --> C["02_integrate_annotate.py (Harmony Donor Integration + Leiden + Markers)"]
    C --> D["02b_apply_annotations.py (7 Brain Lineages + Vascular Deconvolution)"]
    D --> E["PSEUDOBULK_PREP (Python: Donor-Level Raw Count Aggregation)"]
    E --> F["PSEUDOBULK_DE (R: DESeq2 apeglm + edgeR QLF Concordance)"]
    F --> G["PATHWAY_GSEA (R: MSigDB Hallmark & Reactome fgsea + Heatmap)"]
```

## Cohort & Quality Control (`GSE157827`)

- **Source:** Human prefrontal cortex snRNA-seq from Lau et al. (*PNAS*, 2020; NCBI GEO `GSE157827`), comprising 21 samples (12 Alzheimer's disease, 9 normal controls).
- **Per-Sample QC Audit:** Per-sample 5-MAD filtering, a strict snRNA-seq mitochondrial cap (`<= 5%`), and per-sample `Scrublet` doublet removal flagged degraded donor **`AD6`** (`GSM4775565`: 21 nuclei retained, 0.70% retention, median MT 3.85%), which was excluded prior to integration.
- **Final Atlas:** **145,963 high-quality nuclei × 28,068 genes** across **20 donors (11 AD vs. 9 NC)**.

## Key Biological & Statistical Findings

### 1. Seven-Lineage Prefrontal Cortex Atlas & Vascular Deconvolution
Harmony integration across `donor_id` converged in 7 iterations and resolved all 7 major human brain lineages (`ExN`, `InN`, `Oli`, `Ast`, `OPC`, `Mic`, `Vasc`) with clean AD/NC mixing.

<img src="results/atlas/umap_annotated_atlas.png" alt="Annotated Prefrontal Cortex Atlas" width="100%">

Sub-clustering the **70.3% AD-enriched vascular compartment (Cluster 16; 1,648 nuclei)** resolved distinct **Endothelial** (`CLDN5`, `FLT1`, `PECAM1`, `VWF` — sub-cluster 6 at **92.3% AD**), **Pericyte/Mural SMC** (`PDGFRB`, `RGS5`, `ACTA2`), and **Perivascular Fibroblast** (`DCN`, `LUM`, `COL1A1`, `COL1A2`) populations.

<img src="results/atlas/dotplot_vascular_deconvolution_v2.png" alt="Vascular Deconvolution Dot-Plot" width="100%">

### 2. Pseudoreplication Audit & Cross-Method Concordance (`DESeq2` vs. `edgeR`)
Treating individual nuclei as independent replicates in naive cell-level Wilcoxon testing inflated false-positive calls by 10x–100x (e.g., **7,642 DEGs in `ExN`** and **3,968 in `Oli`**). Aggregating raw integer counts per donor and modeling in R with **DESeq2 (`apeglm`)** and **edgeR QLF** achieved **Pearson r = 0.955–0.990** across all 7 lineages and isolated high-confidence hits including microglial **`PTPRG`** (`+3.00 log2FC`, `padj = 9.46e-07`, consensus across both models), astrocytic **`CREB5`** (`+0.85 log2FC`, `padj = 0.0094`) and **`TM7SF2`**, and vascular **`GPCPD1`**.

<img src="results/de/pseudoreplication_audit.png" alt="Pseudoreplication Audit" width="100%">

### 3. Cross-Lineage Pathway Shifts (MSigDB Hallmark & Reactome `fgsea`)
Cutoff-free GSEA on full `DESeq2` Wald-ranked gene lists recovered coordinated disease programs across all 7 lineages:
- **Pan-Brain Bioenergetic Collapse:** `OXIDATIVE_PHOSPHORYLATION` significantly downregulated (`FDR < 0.05`) across **all 7 brain lineages**.
- **Neurovascular Inflammation (`Vasc`):** Significant activation of `INFLAMMATORY_RESPONSE`, `INTERFERON_ALPHA/GAMMA_RESPONSE`, `TNFA_SIGNALING_VIA_NFKB`, `REACTIVE_OXYGEN_SPECIES_PATHWAY`, and `TGF_BETA_SIGNALING`.
- **Astrocyte Metabolic Shutdown (`Ast`):** Significant suppression of `CHOLESTEROL_HOMEOSTASIS`, `FATTY_ACID_METABOLISM`, `PEROXISOME`, and `MTORC1_SIGNALING`.
- **Neuronal Stress (`ExN`):** Significant upregulation of `APOPTOSIS`, `P53_PATHWAY`, and `INTERFERON` signaling alongside mitochondrial decline.

<img src="results/interpretation/heatmap_hallmark_nes_cross_lineage.png" alt="Cross-Lineage Hallmark NES Heatmap" width="100%">

## Repository Structure

```text
NeuroAtlas-DE/
├── .github/workflows/
│   └── ci.yml                      # GitHub Actions CI (Nextflow lint + Python/R test run)
├── bin/
│   ├── 01_qc_preprocess.py         # Per-sample 5-MAD QC, 5% MT cap, Scrublet doublets
│   ├── 02_integrate_annotate.py    # Batch-aware HVGs, Harmony integration, Leiden clustering
│   ├── 02b_apply_annotations.py    # 7-lineage annotation + Cluster 16 vascular deconvolution
│   ├── 03_pseudobulk_prep.py       # Donor-level raw count aggregation + naive Wilcoxon audit
│   ├── 04_run_pseudobulk_de.R      # DESeq2 (apeglm) + edgeR QLF concordance & volcano plots
│   └── 05_pathway_enrichment.R     # Cutoff-free fgseaMultilevel (MSigDB Hallmark & Reactome)
├── envs/
│   ├── python_scverse.yml          # Conda env: Scanpy, Harmony, Scrublet
│   └── r_de.yml                    # Conda env: DESeq2, edgeR, fgsea, ComplexHeatmap
├── modules/
│   ├── pseudobulk.nf               # Nextflow DSL2 process: PSEUDOBULK_PREP
│   ├── pseudobulk_de.nf            # Nextflow DSL2 process: PSEUDOBULK_DE
│   └── pathway_gsea.nf             # Nextflow DSL2 process: PATHWAY_GSEA
├── results/
│   ├── qc/                         # Per-sample QC metrics & donor retention plots
│   ├── atlas/                      # Annotated PFC UMAP & vascular deconvolution dotplot
│   ├── pseudobulk/                 # Donor-level count matrices & naive Wilcoxon baseline
│   ├── de/                         # DESeq2/edgeR summaries, pseudoreplication audit, volcanos
│   └── interpretation/             # Hallmark/Reactome GSEA tables & cross-lineage NES heatmap
├── test_data/
│   └── mini_ad_test.h5ad           # Compact CI fixture (1,200 nuclei x 2,000 genes)
├── main.nf                         # Nextflow DSL2 entrypoint
├── nextflow.config                 # Execution profiles (test, local, conda)
├── LICENSE                         # MIT License
└── README.md
```

## Quick Start (Nextflow DSL2)

```bash
git clone https://github.com/devprakash-d/NeuroAtlas-DE.git
cd NeuroAtlas-DE

# Run end-to-end hybrid Python -> R test profile (1,200-nucleus fixture, ~1 min)
nextflow run main.nf -profile test,standard

# Or using pre-built local Conda environments (neuroatlas_py & neuroatlas_r):
nextflow run main.nf -profile test,local
```

## Design Decisions & Engineering Trade-offs
- **Separate Python (`scverse`) and R (`Bioconductor`) environments:** Eliminates HDF5/C++ solver conflicts and maps 1-to-1 to isolated Nextflow DSL2 process scopes.
- **Raw integer counts preserved in `adata.layers["counts"]`:** Guarantees negative binomial GLMs (`DESeq2`/`edgeR`) receive strictly unnormalized donor-level integer counts rather than log-normalized single-cell values.
- **Cutoff-free `fgsea` over ORA:** Prevents arbitrary fold-change thresholds from masking coordinated 50–200 gene pathway shifts in heterogeneous human postmortem cohorts.
