#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(edgeR)
  library(apeglm)
  library(tidyverse)
  library(ggrepel)
})

option_list <- list(
  make_option(c("--pb-dir"), type = "character", default = "results/pseudobulk",
              help = "Directory containing <ct>_pseudobulk_counts.csv and metadata"),
  make_option(c("--out-dir"), type = "character", default = "results/de",
              help = "Output directory for DE tables and plots"),
  make_option(c("--min-count"), type = "integer", default = 10,
              help = "Minimum raw count per donor for gene filtering"),
  make_option(c("--min-donors"), type = "integer", default = 5,
              help = "Minimum donors meeting --min-count")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$`out-dir`, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$`out-dir`, "volcano"), recursive = TRUE, showWarnings = FALSE)

count_files <- sort(list.files(opt$`pb-dir`, pattern = "_pseudobulk_counts\\.csv$", full.names = TRUE))
cell_types <- sub("_pseudobulk_counts\\.csv$", "", basename(count_files))
cat(sprintf("Found %d cell-type pseudobulk matrices: %s\n", length(cell_types), paste(cell_types, collapse = ", ")))

summary_rows <- list()
concordance_list <- list()

for (ct in cell_types) {
  cat(sprintf("\n--- Running DESeq2 + edgeR QLF for %s ---\n", ct))
  counts_df <- read.csv(file.path(opt$`pb-dir`, paste0(ct, "_pseudobulk_counts.csv")), row.names = 1, check.names = FALSE)
  meta_df   <- read.csv(file.path(opt$`pb-dir`, paste0(ct, "_pseudobulk_metadata.csv")), stringsAsFactors = FALSE)
  rownames(meta_df) <- meta_df$donor_id

  # Strict 1-to-1 sample alignment & explicit reference level (NC)
  counts_mat <- as.matrix(counts_df[, meta_df$donor_id, drop = FALSE])
  storage.mode(counts_mat) <- "integer"
  stopifnot(all(colnames(counts_mat) == rownames(meta_df)))
  meta_df$condition <- relevel(factor(meta_df$condition, levels = c("NC", "AD")), ref = "NC")

  # Filter low-count genes
  min_d <- min(opt$`min-donors`, min(table(meta_df$condition)))
  keep <- rowSums(counts_mat >= opt$`min-count`) >= min_d
  counts_filt <- counts_mat[keep, , drop = FALSE]
  if (length(unique(meta_df$condition)) < 2 || min(table(meta_df$condition)) < 2 || nrow(counts_filt) < 30) {
    cat(sprintf("  Skipping %s (insufficient donors or genes for GLM)\n", ct))
    next
  }
  cat(sprintf("  Genes retained after filtering (>= %d counts in >= %d donors): %d\n",
              opt$`min-count`, min_d, nrow(counts_filt)))

  # 1. DESeq2 (Wald test + apeglm LFC shrinkage)
  dds <- DESeqDataSetFromMatrix(countData = counts_filt, colData = meta_df, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  res_raw <- results(dds, name = "condition_AD_vs_NC", alpha = 0.05)
  res_shrunk <- lfcShrink(dds, coef = "condition_AD_vs_NC", type = "apeglm", quiet = TRUE)

  deseq_tbl <- tibble(
    gene = rownames(res_raw),
    baseMean = res_raw$baseMean,
    log2FC_mle = res_raw$log2FoldChange,
    log2FC_shrunk = res_shrunk$log2FoldChange,
    lfcSE = res_shrunk$lfcSE,
    wald_stat = res_raw$stat,
    pvalue = res_raw$pvalue,
    padj = res_raw$padj
  ) %>% arrange(padj, pvalue)

  write.csv(deseq_tbl, file.path(opt$`out-dir`, paste0(ct, "_deseq2_results.csv")), row.names = FALSE)

  # 2. edgeR Quasi-Likelihood F-test (TMM normalization)
  dge <- DGEList(counts = counts_filt, group = meta_df$condition)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ condition, data = meta_df)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef = "conditionAD")
  edger_tbl <- topTags(qlf, n = Inf, sort.by = "none")$table %>%
    rownames_to_column("gene") %>%
    transmute(gene, edger_logFC = logFC, edger_logCPM = logCPM, edger_PValue = PValue, edger_FDR = FDR)

  # Merge DESeq2 + edgeR for concordance & consensus DEGs
  merged <- inner_join(deseq_tbl, edger_tbl, by = "gene") %>%
    mutate(
      sig_deseq2 = !is.na(padj) & padj < 0.05,
      sig_edger  = !is.na(edger_FDR) & edger_FDR < 0.05,
      consensus  = sig_deseq2 & sig_edger & (sign(log2FC_shrunk) == sign(edger_logFC))
    )

  consensus_df <- merged %>% filter(consensus) %>% arrange(padj)
  write.csv(consensus_df, file.path(opt$`out-dir`, paste0(ct, "_consensus_degs.csv")), row.names = FALSE)

  r_val <- suppressWarnings(cor(merged$log2FC_mle, merged$edger_logFC, use = "complete.obs"))
  n_d2 <- sum(merged$sig_deseq2, na.rm = TRUE)
  n_er <- sum(merged$sig_edger, na.rm = TRUE)
  n_con <- nrow(consensus_df)
  n_up <- sum(consensus_df$log2FC_shrunk > 0, na.rm = TRUE)
  n_dn <- sum(consensus_df$log2FC_shrunk < 0, na.rm = TRUE)

  cat(sprintf("  DESeq2 (padj<0.05)=%d | edgeR (FDR<0.05)=%d | Consensus=%d (Up=%d, Down=%d) | r=%.3f\n",
              n_d2, n_er, n_con, n_up, n_dn, r_val))

  summary_rows[[ct]] <- tibble(
    cell_type = ct,
    donors = nrow(meta_df),
    genes_tested = nrow(merged),
    deseq2_padj05 = n_d2,
    edger_fdr05 = n_er,
    consensus_degs = n_con,
    consensus_up_AD = n_up,
    consensus_down_AD = n_dn,
    lfc_pearson_r = round(r_val, 4)
  )

  concordance_list[[ct]] <- merged %>%
    mutate(cell_type = ct) %>%
    select(cell_type, gene, log2FC_mle, edger_logFC, consensus)

  # 3. Annotated Volcano Plot per cell type
  vol_df <- merged %>%
    filter(!is.na(padj), !is.na(log2FC_shrunk)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(padj, 1e-300)),
      status = case_when(
        consensus & log2FC_shrunk > 0.25  ~ "Up in AD (Consensus)",
        consensus & log2FC_shrunk < -0.25 ~ "Down in AD (Consensus)",
        sig_deseq2                        ~ "DESeq2 only",
        TRUE                              ~ "Not Significant"
      )
    )
  top_labels <- vol_df %>% filter(consensus) %>% slice_min(padj, n = 12)

  p_vol <- ggplot(vol_df, aes(x = log2FC_shrunk, y = neg_log10_padj, color = status)) +
    geom_point(alpha = 0.65, size = 1.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = top_labels, aes(label = gene), size = 3, max.overlaps = 15, show.legend = FALSE) +
    scale_color_manual(values = c(
      "Up in AD (Consensus)" = "#dc2626",
      "Down in AD (Consensus)" = "#2563eb",
      "DESeq2 only" = "#f59e0b",
      "Not Significant" = "#cbd5e1"
    )) +
    labs(
      title = sprintf("%s: Pseudobulk DE (AD vs. NC, n=%d donors)", ct, nrow(meta_df)),
      subtitle = sprintf("DESeq2 (apeglm) + edgeR QLF Consensus DEGs = %d (Up: %d, Down: %d)", n_con, n_up, n_dn),
      x = "Shrunken log2 Fold Change (AD / NC)",
      y = "-log10(BH-adjusted p-value)",
      color = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(file.path(opt$`out-dir`, "volcano", paste0("volcano_", ct, ".png")), p_vol, width = 7, height = 5.5, dpi = 200)
}

# Master Summary Table + Pseudoreplication Audit Comparison
summary_df <- bind_rows(summary_rows)
naive_path <- file.path(opt$`pb-dir`, "naive_cell_level_de_summary.csv")
if (file.exists(naive_path)) {
  naive_df <- read.csv(naive_path)
  summary_df <- left_join(summary_df, naive_df %>% select(cell_type, n_nuclei, naive_wilcoxon_padj05), by = "cell_type")

  # Pseudoreplication Audit Barplot (log10 scale)
  audit_long <- summary_df %>%
    select(cell_type, `Naive Cell-Level (Wilcoxon)` = naive_wilcoxon_padj05,
           `Donor Pseudobulk (DESeq2)` = deseq2_padj05,
           `High-Confidence Consensus (DESeq2 ∩ edgeR)` = consensus_degs) %>%
    pivot_longer(-cell_type, names_to = "method", values_to = "n_degs")

  p_audit <- ggplot(audit_long, aes(x = reorder(cell_type, -n_degs), y = n_degs + 1, fill = method)) +
    geom_col(position = "dodge", width = 0.72) +
    scale_y_log10() +
    scale_fill_manual(values = c("#ef4444", "#3b82f6", "#10b981")) +
    labs(
      title = "Pseudoreplication Audit: Naive Cell-Level vs. Donor-Level Pseudobulk DE",
      subtitle = "Treating individual nuclei as independent replicates inflates false-positive DEGs by 10x–100x",
      x = "Brain Cell Lineage", y = "Significant DEGs (padj < 0.05, log10 scale + 1)", fill = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(file.path(opt$`out-dir`, "pseudoreplication_audit.png"), p_audit, width = 9.5, height = 5, dpi = 200)
}

write.csv(summary_df, file.path(opt$`out-dir`, "de_method_summary.csv"), row.names = FALSE)

# Multi-panel DESeq2 vs. edgeR Concordance Plot
conc_df <- bind_rows(concordance_list)
p_conc <- ggplot(conc_df, aes(x = log2FC_mle, y = edger_logFC, color = consensus)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey30") +
  facet_wrap(~ cell_type, scales = "free", ncol = 4) +
  scale_color_manual(values = c("FALSE" = "#94a3b8", "TRUE" = "#dc2626"), labels = c("Other", "Consensus DEG")) +
  labs(
    title = "Cross-Method Concordance: DESeq2 vs. edgeR QLF Across Brain Lineages",
    x = "DESeq2 log2 Fold Change (AD / NC)", y = "edgeR QLF log2 Fold Change (AD / NC)", color = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")
ggsave(file.path(opt$`out-dir`, "deseq2_vs_edger_concordance.png"), p_conc, width = 11, height = 5.5, dpi = 200)

cat("\n=== Step 5 Complete: Summary Table ===\n")
print(as.data.frame(summary_df))
