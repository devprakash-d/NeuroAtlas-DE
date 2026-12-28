#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(fgsea)
  library(msigdbr)
  library(tidyverse)
  library(ComplexHeatmap)
  library(circlize)
})

option_list <- list(
  make_option(c("--de-dir"), type = "character", default = "results/de",
              help = "Directory with <ct>_deseq2_results.csv files"),
  make_option(c("--out-dir"), type = "character", default = "results/interpretation",
              help = "Output directory for GSEA tables and heatmaps")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$`out-dir`, recursive = TRUE, showWarnings = FALSE)

# Load MSigDB Hallmark (H) and Reactome (C2:CP:REACTOME) gene sets
cat("Loading MSigDB Hallmark and Reactome human gene sets...\n")
hallmark_df <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_sets <- split(hallmark_df$gene_symbol, hallmark_df$gs_name)

reactome_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
reactome_sets <- split(reactome_df$gene_symbol, reactome_df$gs_name)

de_files <- sort(list.files(opt$`de-dir`, pattern = "_deseq2_results\\.csv$", full.names = TRUE))
cell_types <- sub("_deseq2_results\\.csv$", "", basename(de_files))

all_hallmark <- list()
all_reactome <- list()

set.seed(42)
for (ct in cell_types) {
  df <- read.csv(file.path(opt$`de-dir`, paste0(ct, "_deseq2_results.csv")), stringsAsFactors = FALSE)
  ranked <- df %>%
    filter(!is.na(wald_stat), !is.na(gene), gene != "") %>%
    group_by(gene) %>%
    slice_max(abs(wald_stat), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(desc(wald_stat))

  ranks <- setNames(ranked$wald_stat, ranked$gene)

  # 1. MSigDB Hallmark GSEA
  fg_h <- fgseaMultilevel(pathways = hallmark_sets, stats = ranks, minSize = 15, maxSize = 500) %>%
    as_tibble() %>%
    mutate(
      cell_type = ct,
      leadingEdge = map_chr(leadingEdge, ~ paste(head(.x, 10), collapse = ";"))
    ) %>%
    arrange(padj, desc(abs(NES)))
  all_hallmark[[ct]] <- fg_h

  # 2. Reactome GSEA
  fg_r <- fgseaMultilevel(pathways = reactome_sets, stats = ranks, minSize = 15, maxSize = 500) %>%
    as_tibble() %>%
    mutate(
      cell_type = ct,
      leadingEdge = map_chr(leadingEdge, ~ paste(head(.x, 10), collapse = ";"))
    ) %>%
    arrange(padj, desc(abs(NES)))
  all_reactome[[ct]] <- fg_r

  cat(sprintf("  %4s | Hallmark (padj<0.05): %2d | Reactome (padj<0.05): %3d\n",
              ct, sum(fg_h$padj < 0.05, na.rm = TRUE), sum(fg_r$padj < 0.05, na.rm = TRUE)))
}

hallmark_all <- bind_rows(all_hallmark)
reactome_all <- bind_rows(all_reactome)

write.csv(hallmark_all, file.path(opt$`out-dir`, "gsea_hallmark_all_lineages.csv"), row.names = FALSE)
write.csv(reactome_all, file.path(opt$`out-dir`, "gsea_reactome_all_lineages.csv"), row.names = FALSE)

# Build Cross-Lineage Hallmark NES Matrix (pathways significant in >=1 lineage)
sig_pathways <- hallmark_all %>%
  filter(!is.na(padj), padj < 0.05) %>%
  pull(pathway) %>%
  unique()

if (length(sig_pathways) >= 2) {
  nes_mat <- hallmark_all %>%
    filter(pathway %in% sig_pathways) %>%
    mutate(pathway = sub("^HALLMARK_", "", pathway)) %>%
    select(pathway, cell_type, NES) %>%
    pivot_wider(names_from = cell_type, values_from = NES, values_fill = 0) %>%
    column_to_rownames("pathway") %>%
    as.matrix()

  padj_mat <- hallmark_all %>%
    filter(pathway %in% sig_pathways) %>%
    mutate(pathway = sub("^HALLMARK_", "", pathway)) %>%
    select(pathway, cell_type, padj) %>%
    pivot_wider(names_from = cell_type, values_from = padj, values_fill = 1) %>%
    column_to_rownames("pathway") %>%
    as.matrix()
  padj_mat <- padj_mat[rownames(nes_mat), colnames(nes_mat), drop = FALSE]

  col_fun <- colorRamp2(c(-2.5, 0, 2.5), c("#2563eb", "#ffffff", "#dc2626"))
  ht <- Heatmap(
    nes_mat,
    name = "NES\n(AD vs NC)",
    col = col_fun,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = "MSigDB Hallmark Pathway Shifts Across Brain Lineages in AD (* FDR < 0.05)",
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!is.na(padj_mat[i, j]) && padj_mat[i, j] < 0.05) {
        grid.text("*", x, y, gp = gpar(fontsize = 11, fontface = "bold", col = "black"))
      }
    }
  )

  png(file.path(opt$`out-dir`, "heatmap_hallmark_nes_cross_lineage.png"), width = 2200, height = max(1400, nrow(nes_mat) * 65 + 400), res = 220)
  draw(ht, padding = unit(c(8, 8, 8, 25), "mm"))
  dev.off()
  cat(sprintf("\nSaved Cross-Lineage Hallmark Heatmap (%d significant pathways).\n", nrow(nes_mat)))
}

# Print top 12 Hallmark findings across the atlas
cat("\n=== Top 12 Hallmark Pathway Findings (AD vs. NC) ===\n")
top_h <- hallmark_all %>%
  filter(!is.na(padj), padj < 0.05) %>%
  mutate(pathway = sub("^HALLMARK_", "", pathway), NES = round(NES, 2), padj = signif(padj, 3)) %>%
  select(cell_type, pathway, NES, padj, leadingEdge) %>%
  head(12)
print(as.data.frame(top_h))
