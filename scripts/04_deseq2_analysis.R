#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(org.Dm.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(dplyr)
  library(tibble)
})

setwd("~/ngs_trackA")

# ------------------------------------------------------------------
# 1. Sample metadata (matches Zenodo 6457007 / GEO GSE18508)
# ------------------------------------------------------------------
coldata <- data.frame(
  sample    = c("GSM461176","GSM461177","GSM461178","GSM461179","GSM461180","GSM461181","GSM461182"),
  treatment = factor(c("untreated","untreated","untreated","treated","treated","treated","untreated"),
                     levels = c("untreated", "treated")),
  layout    = factor(c("SE","PE","PE","SE","PE","PE","SE"), levels = c("SE", "PE")),
  row.names = c("GSM461176","GSM461177","GSM461178","GSM461179","GSM461180","GSM461181","GSM461182")
)

# ------------------------------------------------------------------
# 2. Load & merge all 7 supplied featureCounts files
# ------------------------------------------------------------------
files <- sapply(rownames(coldata), function(s) {
  hit <- list.files("counts_full", pattern = paste0("^", s, "_.*\\.counts$"), full.names = TRUE)
  stopifnot(length(hit) == 1)
  hit
})

first_df <- read.table(files[1], header = TRUE, stringsAsFactors = FALSE)
gene_ids <- first_df$Geneid

count_mat <- sapply(files, function(f) {
  df <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
  stopifnot(identical(df$Geneid, gene_ids))
  as.integer(df[, 2])
})
rownames(count_mat) <- gene_ids
colnames(count_mat) <- rownames(coldata)

stopifnot(all(colnames(count_mat) == rownames(coldata)))
write.csv(count_mat, "deseq2/seven_sample_raw_counts.csv", row.names = TRUE)
write.csv(coldata,   "deseq2/sample_metadata.csv",         row.names = TRUE)

cat("=== Count Matrix & Metadata Verified ===\n")
cat("Total genes in raw matrix:", nrow(count_mat), "\n")
cat("Samples:", paste(colnames(count_mat), collapse = ", "), "\n\n")

# ------------------------------------------------------------------
# 3. Low-count filtering & DESeq2 (~ layout + treatment)
# ------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData   = coldata,
  design    = ~ layout + treatment
)

# Keep genes with >= 10 counts in at least 3 samples (smallest group size = 3 treated)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
dds$treatment <- relevel(dds$treatment, ref = "untreated")

cat("Genes retained after low-count filtering (>=10 in >=3 samples):", nrow(dds), "\n\n")

dds <- DESeq(dds)
res <- results(dds, contrast = c("treatment", "treated", "untreated"), alpha = 0.05)

res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id")

# Annotate FlyBase IDs with official Drosophila symbols & gene names
res_df$symbol <- AnnotationDbi::mapIds(
  org.Dm.eg.db, keys = res_df$gene_id, column = "SYMBOL",
  keytype = "FLYBASE", multiVals = "first"
)
res_df$gene_name <- AnnotationDbi::mapIds(
  org.Dm.eg.db, keys = res_df$gene_id, column = "GENENAME",
  keytype = "FLYBASE", multiVals = "first"
)

res_df <- res_df %>% dplyr::arrange(padj, pvalue)

# ------------------------------------------------------------------
# 4. Filter significant DEGs (padj < 0.05 & |log2FC| >= 1) & export CSVs
# ------------------------------------------------------------------
padj_cutoff <- 0.05
lfc_cutoff  <- 1.0

sig_df <- res_df %>%
  dplyr::filter(!is.na(padj) & padj < padj_cutoff & abs(log2FoldChange) >= lfc_cutoff)

top10_up <- sig_df %>%
  dplyr::filter(log2FoldChange >= lfc_cutoff) %>%
  dplyr::arrange(padj, dplyr::desc(log2FoldChange)) %>%
  head(10)

top10_down <- sig_df %>%
  dplyr::filter(log2FoldChange <= -lfc_cutoff) %>%
  dplyr::arrange(padj, log2FoldChange) %>%
  head(10)

write.csv(res_df,     "deseq2/DESeq2_full_results.csv",        row.names = FALSE)
write.csv(sig_df,     "deseq2/DESeq2_significant_DEGs.csv",    row.names = FALSE)
write.csv(top10_up,   "deseq2/DESeq2_top10_upregulated.csv",   row.names = FALSE)
write.csv(top10_down, "deseq2/DESeq2_top10_downregulated.csv", row.names = FALSE)

cat("=== DESeq2 Summary (treated vs untreated; design: ~ layout + treatment) ===\n")
cat("Significant at padj < 0.05 (any |log2FC|):", sum(!is.na(res_df$padj) & res_df$padj < 0.05), "\n")
cat("Significant DEGs (padj < 0.05 & |log2FC| >= 1):", nrow(sig_df), "\n")
cat("  Upregulated   (log2FC >=  1):", sum(sig_df$log2FoldChange >=  1), "\n")
cat("  Downregulated (log2FC <= -1):", sum(sig_df$log2FoldChange <= -1), "\n\n")

cat("=== Target Gene Check: pasilla (ps) ===\n")
print(res_df %>% dplyr::filter(symbol == "ps" | gene_id == "FBgn0261552") %>%
        dplyr::select(gene_id, symbol, baseMean, log2FoldChange, pvalue, padj))

cat("\n=== Top 10 Upregulated Genes ===\n")
print(top10_up %>% dplyr::select(gene_id, symbol, log2FoldChange, padj, gene_name))

cat("\n=== Top 10 Downregulated Genes ===\n")
print(top10_down %>% dplyr::select(gene_id, symbol, log2FoldChange, padj, gene_name))

# ------------------------------------------------------------------
# 5. Plot 1 & 2: p-value and padj histograms
# ------------------------------------------------------------------
p_pval <- ggplot(res_df %>% dplyr::filter(!is.na(pvalue)), aes(x = pvalue)) +
  geom_histogram(bins = 40, fill = "#2B5C8F", color = "white", alpha = 0.9) +
  theme_bw(base_size = 12) +
  labs(title = "Distribution of Raw p-values (Treated vs. Untreated)",
       subtitle = "DESeq2 design: ~ layout + treatment",
       x = "Raw p-value", y = "Number of Genes")
ggsave("plots/01_pvalue_histogram.png", p_pval, width = 7, height = 5, dpi = 300)

p_padj <- ggplot(res_df %>% dplyr::filter(!is.na(padj)), aes(x = padj)) +
  geom_histogram(bins = 40, fill = "#C0504D", color = "white", alpha = 0.9) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "black") +
  theme_bw(base_size = 12) +
  labs(title = "Distribution of Benjamini-Hochberg Adjusted p-values (padj)",
       subtitle = "Dashed line indicates padj = 0.05",
       x = "Adjusted p-value (padj)", y = "Number of Genes")
ggsave("plots/02_padj_histogram.png", p_padj, width = 7, height = 5, dpi = 300)

# ------------------------------------------------------------------
# 6. Plot 3: Annotated Volcano Plot
# ------------------------------------------------------------------
volc_df <- res_df %>%
  dplyr::filter(!is.na(padj) & !is.na(log2FoldChange)) %>%
  dplyr::mutate(
    status = dplyr::case_when(
      padj < padj_cutoff & log2FoldChange >=  lfc_cutoff ~ "Upregulated",
      padj < padj_cutoff & log2FoldChange <= -lfc_cutoff ~ "Downregulated",
      TRUE ~ "Not Significant"
    ),
    label_text = ifelse(!is.na(symbol), symbol, gene_id),
    neg_log10_padj = -log10(pmax(padj, 1e-300))
  )

label_ids <- unique(c(head(top10_up$gene_id, 8), head(top10_down$gene_id, 8), "FBgn0261552"))
volc_labels <- volc_df %>% dplyr::filter(gene_id %in% label_ids)

p_volc <- ggplot(volc_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_color_manual(values = c("Downregulated" = "#2B5C8F",
                                "Not Significant" = "grey70",
                                "Upregulated" = "#C0504D")) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = volc_labels, aes(label = label_text),
                  size = 3.2, max.overlaps = 20, show.legend = FALSE) +
  theme_bw(base_size = 12) +
  labs(title = "Volcano Plot: Pasilla RNAi (Treated vs. Untreated)",
       subtitle = paste0("Cutoffs: padj < 0.05 & |log2FC| >= 1 (Up: ",
                         sum(volc_df$status == "Upregulated"), ", Down: ",
                         sum(volc_df$status == "Downregulated"), ")"),
       x = expression(log[2]*" Fold Change (Treated / Untreated)"),
       y = expression(-log[10]*"(adjusted p-value)"),
       color = "Regulation")
ggsave("plots/03_volcano_plot.png", p_volc, width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------------
# 7. Variance Stabilizing Transformation (VST) for Heatmap & PCA
# ------------------------------------------------------------------
vsd <- vst(dds, blind = FALSE)

# Plot 4: Heatmap of top 25 significant DEGs
top_n <- min(25, nrow(sig_df))
top_genes <- head(sig_df$gene_id, top_n)
mat_top <- assay(vsd)[top_genes, , drop = FALSE]

row_labels <- sapply(top_genes, function(g) {
  sym <- sig_df$symbol[match(g, sig_df$gene_id)]
  if (!is.na(sym) && nzchar(sym)) paste0(sym, " (", g, ")") else g
})
rownames(mat_top) <- row_labels

ann_col <- as.data.frame(colData(vsd)[, c("treatment", "layout")])
ann_colors <- list(
  treatment = c(untreated = "#4E79A7", treated = "#E15759"),
  layout    = c(SE = "#F28E2B", PE = "#59A14F")
)

png("plots/04_top25_deg_heatmap.png", width = 2400, height = 2700, res = 300)
pheatmap(
  mat_top,
  scale = "row",
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  fontsize_row = 8,
  fontsize_col = 10,
  main = paste("Top", top_n, "Significant DEGs (VST, Row Z-Score)")
)
dev.off()

# Plot 5: PCA Plot (Treatment + Layout)
pca_data <- plotPCA(vsd, intgroup = c("treatment", "layout"), returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = treatment, shape = layout)) +
  geom_point(size = 4.5, alpha = 0.9) +
  geom_text_repel(aes(label = name), size = 3.5, show.legend = FALSE) +
  scale_color_manual(values = c(untreated = "#2B5C8F", treated = "#C0504D")) +
  theme_bw(base_size = 12) +
  labs(title = "PCA of VST-Normalized Gene Expression (7 Samples)",
       subtitle = "Evaluating separation by treatment and sequencing layout (SE vs. PE)",
       x = paste0("PC1: ", percentVar[1], "% variance"),
       y = paste0("PC2: ", percentVar[2], "% variance"),
       color = "Treatment", shape = "Sequencing Layout")
ggsave("plots/05_pca_plot.png", p_pca, width = 7.5, height = 5.5, dpi = 300)

# Plot 6: Sample-to-Sample Euclidean Distance Heatmap
sample_dists <- dist(t(assay(vsd)))
sample_dist_mat <- as.matrix(sample_dists)
rownames(sample_dist_mat) <- paste(colnames(vsd), coldata$treatment, coldata$layout, sep = " | ")
colnames(sample_dist_mat) <- colnames(vsd)

png("plots/06_sample_distance_heatmap.png", width = 2200, height = 1800, res = 300)
pheatmap(
  sample_dist_mat,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  col = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  main = "Sample-to-Sample Euclidean Distances (VST)"
)
dev.off()

cat("\n=== All DESeq2 CSVs saved to deseq2/ and 6 plots saved to plots/ ===\n")
