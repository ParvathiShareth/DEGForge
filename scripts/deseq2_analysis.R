#!/usr/bin/env Rscript
############################################################
# DEGForge: DESeq2 differential expression analysis
#
# Fully driven by two tables, so the same script works for any
# experiment (tissues, developmental stages, treatments, ...):
#   --samples    CSV with columns: sample,group
#   --contrasts  CSV with columns: Contrast_ID,Comparison,Test_Group,Reference_Group
#
# Example:
#   Rscript deseq2_analysis.R \
#     --counts results/counts/gene_counts.txt \
#     --samples config/samples.csv \
#     --contrasts config/contrasts.csv \
#     --outdir results/deseq2
############################################################

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

############################
# 1. ARGUMENTS
############################

option_list <- list(
  make_option("--counts", type = "character", help = "featureCounts output (gene_counts.txt)"),
  make_option("--samples", type = "character", help = "Sample table CSV (sample,group)"),
  make_option("--contrasts", type = "character", help = "Contrast table CSV"),
  make_option("--outdir", type = "character", help = "Output directory"),
  make_option("--padj", type = "double", default = 0.05, help = "Adjusted p-value cutoff [default %default]"),
  make_option("--lfc", type = "double", default = 1, help = "Absolute log2 fold-change cutoff [default %default]"),
  make_option("--min-count", type = "integer", default = 10, dest = "min_count",
              help = "Minimum read count for the low-count filter [default %default]"),
  make_option("--min-samples", type = "integer", default = 3, dest = "min_samples",
              help = "Number of samples that must reach --min-count [default %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

for (arg in c("counts", "samples", "contrasts", "outdir")) {
  if (is.null(opt[[arg]])) stop("Missing required argument --", arg)
}

output_dir <- opt$outdir
de_dir <- file.path(output_dir, "differential_expression")
dir.create(de_dir, recursive = TRUE, showWarnings = FALSE)

############################
# 2. READ FEATURECOUNTS FILE
############################

fc <- read.delim(opt$counts, comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
cat("\nfeatureCounts table dimensions:", dim(fc), "\n")

if (anyDuplicated(fc$Geneid)) stop("Duplicate Geneid values in the featureCounts table")

# Columns 1-6 are Geneid, Chr, Start, End, Strand, Length
count_matrix <- as.matrix(fc[, 7:ncol(fc)])

# Column names are BAM paths: <outdir>/star/<SRR_ID>/Aligned.sortedByCoord.out.bam
colnames(count_matrix) <- basename(dirname(colnames(count_matrix)))
rownames(count_matrix) <- fc$Geneid
storage.mode(count_matrix) <- "integer"

cat("Count matrix:", nrow(count_matrix), "genes x", ncol(count_matrix), "samples\n")

############################
# 3. SAMPLE METADATA
############################

sample_info <- read.csv(opt$samples, stringsAsFactors = FALSE, strip.white = TRUE)
if (!all(c("sample", "group") %in% colnames(sample_info))) {
  stop("Sample table must have columns: sample, group")
}

group_levels <- unique(sample_info$group)   # order of first appearance

only_in_counts <- setdiff(colnames(count_matrix), sample_info$sample)
only_in_meta <- setdiff(sample_info$sample, colnames(count_matrix))
if (length(only_in_counts) > 0 || length(only_in_meta) > 0) {
  cat("In count matrix but not in sample table:", only_in_counts, "\n")
  cat("In sample table but not in count matrix:", only_in_meta, "\n")
  stop("Sample names in the count matrix do not match the sample table")
}

sample_info <- sample_info[match(colnames(count_matrix), sample_info$sample), , drop = FALSE]
rownames(sample_info) <- sample_info$sample
sample_info$group <- factor(sample_info$group, levels = group_levels)
stopifnot(identical(colnames(count_matrix), rownames(sample_info)))

cat("\nSamples per group:\n")
print(table(sample_info$group))
if (any(table(sample_info$group) < 2)) {
  stop("Every group needs at least 2 samples for DESeq2")
}

############################
# 4. CONTRASTS
############################

contrasts <- read.csv(opt$contrasts, stringsAsFactors = FALSE, strip.white = TRUE)
required_cols <- c("Contrast_ID", "Comparison", "Test_Group", "Reference_Group")
if (!all(required_cols %in% colnames(contrasts))) {
  stop("Contrast table must have columns: ", paste(required_cols, collapse = ", "))
}
bad <- setdiff(c(contrasts$Test_Group, contrasts$Reference_Group), group_levels)
if (length(bad) > 0) stop("Contrast groups not found in sample table: ", paste(unique(bad), collapse = ", "))

############################
# 5. SAVE RAW COUNTS
############################

write.csv(count_matrix, file.path(output_dir, "raw_count_matrix.csv"))

############################
# 6. DESEQ2 OBJECT + FILTER
############################

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = sample_info, design = ~ group)
cat("\nInitial number of genes:", nrow(dds), "\n")

keep <- rowSums(counts(dds) >= opt$min_count) >= opt$min_samples
dds <- dds[keep, ]
cat("Genes retained after filtering (>=", opt$min_count, "reads in >=", opt$min_samples,
    "samples):", nrow(dds), "\n")

############################
# 7. RUN DESEQ2
############################

dds <- DESeq(dds)
cat("\nAvailable coefficients:\n")
print(resultsNames(dds))

write.csv(counts(dds, normalized = TRUE), file.path(output_dir, "normalized_counts.csv"))

############################
# 8. VST + PCA
############################

vsd <- vst(dds, blind = FALSE)

pca_data <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = group, label = name)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  theme_bw() +
  ggtitle("PCA of RNA-seq samples (VST)")

ggsave(file.path(output_dir, "PCA_plot.pdf"), pca_plot, width = 8, height = 6)
ggsave(file.path(output_dir, "PCA_plot.png"), pca_plot, width = 8, height = 6, dpi = 300)
write.csv(pca_data, file.path(output_dir, "PCA_coordinates.csv"))

############################
# 9. SAMPLE DISTANCE HEATMAP
############################

sample_dist_matrix <- as.matrix(dist(t(assay(vsd))))
rownames(sample_dist_matrix) <- colnames(vsd)
colnames(sample_dist_matrix) <- colnames(vsd)

annotation_col <- data.frame(Group = sample_info$group, row.names = rownames(sample_info))

draw_heatmap <- function() {
  pheatmap(sample_dist_matrix, annotation_col = annotation_col, main = "Sample Distance Heatmap")
}

pdf(file.path(output_dir, "sample_distance_heatmap.pdf"), width = 9, height = 8)
draw_heatmap()
invisible(dev.off())

png(file.path(output_dir, "sample_distance_heatmap.png"), width = 2400, height = 2200, res = 300)
draw_heatmap()
invisible(dev.off())

############################
# 10. DEG ANALYSIS PER CONTRAST
############################

run_deg_analysis <- function(dds, contrast_id, comparison, test, reference, padj_cut, lfc_cut, out_root) {

  out_dir <- file.path(out_root, paste0(contrast_id, "_", comparison))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\n====================================\n")
  cat("Running", contrast_id, ":", comparison, "(", test, "vs", reference, ")\n")
  cat("====================================\n")

  res <- results(dds, contrast = c("group", test, reference), alpha = padj_cut)

  # Geneid FIRST: create_DESeq2_master.py and downstream tools rely on this layout
  res_df <- data.frame(Geneid = rownames(res), as.data.frame(res), row.names = NULL, check.names = FALSE)

  write.csv(res_df, file.path(out_dir, "all_results.csv"), row.names = FALSE)

  is_sig <- !is.na(res_df$padj) & res_df$padj < padj_cut & abs(res_df$log2FoldChange) >= lfc_cut
  deg <- res_df[is_sig, ]
  deg <- deg[order(deg$padj), ]
  upregulated <- deg[deg$log2FoldChange >= lfc_cut, ]
  downregulated <- deg[deg$log2FoldChange <= -lfc_cut, ]

  write.csv(deg, file.path(out_dir, "DEGs.csv"), row.names = FALSE)
  write.csv(upregulated, file.path(out_dir, "upregulated.csv"), row.names = FALSE)
  write.csv(downregulated, file.path(out_dir, "downregulated.csv"), row.names = FALSE)

  summary_table <- data.frame(
    Contrast_ID = contrast_id,
    Comparison = comparison,
    Total_DEGs = nrow(deg),
    Upregulated = nrow(upregulated),
    Downregulated = nrow(downregulated)
  )
  write.csv(summary_table, file.path(out_dir, "summary.csv"), row.names = FALSE)

  cat("Total DEGs:", nrow(deg), "| Up:", nrow(upregulated), "| Down:", nrow(downregulated), "\n")

  # Volcano plot
  res_df$Significance <- "Not Significant"
  res_df$Significance[!is.na(res_df$padj) & res_df$padj < padj_cut & res_df$log2FoldChange >= lfc_cut] <- "Upregulated"
  res_df$Significance[!is.na(res_df$padj) & res_df$padj < padj_cut & res_df$log2FoldChange <= -lfc_cut] <- "Downregulated"
  res_df$minus_log10_padj <- -log10(res_df$padj)
  plot_df <- res_df[!is.na(res_df$minus_log10_padj), ]

  volcano_plot <- ggplot(plot_df, aes(x = log2FoldChange, y = minus_log10_padj, color = Significance)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c("Upregulated" = "#d62728", "Downregulated" = "#1f77b4", "Not Significant" = "grey70")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
    theme_bw() +
    xlab("log2 Fold Change") +
    ylab("-log10 adjusted p-value") +
    ggtitle(paste0("Volcano Plot: ", test, " vs ", reference))

  ggsave(file.path(out_dir, "volcano.pdf"), volcano_plot, width = 8, height = 6)
  ggsave(file.path(out_dir, "volcano.png"), volcano_plot, width = 8, height = 6, dpi = 300)

  summary_table
}

summaries <- lapply(seq_len(nrow(contrasts)), function(i) {
  run_deg_analysis(
    dds,
    contrast_id = contrasts$Contrast_ID[i],
    comparison = contrasts$Comparison[i],
    test = contrasts$Test_Group[i],
    reference = contrasts$Reference_Group[i],
    padj_cut = opt$padj,
    lfc_cut = opt$lfc,
    out_root = de_dir
  )
})

combined_summary <- do.call(rbind, summaries)
write.csv(combined_summary, file.path(output_dir, "DESeq2_summary_all_contrasts.csv"), row.names = FALSE)

cat("\n====================================\nFINAL DEG SUMMARY\n====================================\n")
print(combined_summary)

############################
# 11. SAVE OBJECTS + SESSION INFO
############################

saveRDS(dds, file.path(output_dir, "DESeq2_dds_object.rds"))
saveRDS(vsd, file.path(output_dir, "DESeq2_vst_object.rds"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

cat("\nDESeq2 analysis completed. Results saved in:", output_dir, "\n")
