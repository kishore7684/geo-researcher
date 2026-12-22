args <- commandArgs(trailingOnly = TRUE)

input_dir <- if (length(args) >= 1) args[1] else "/input"
output_dir <- if (length(args) >= 2) args[2] else "/output"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
    library(DESeq2)
})

cat("====================================\n")
cat("GEO Research Copilot: DESeq2\n")
cat("====================================\n")

# 1. Load input files

counts_file <- file.path(input_dir, "raw_counts.tsv")
metadata_file <- file.path(input_dir, "sample_metadata.tsv")

if (!file.exists(counts_file)) {
    stop("Count matrix not found: ", counts_file)
}

if (!file.exists(metadata_file)) {
    stop("Sample metadata not found: ", metadata_file)
}

counts_df <- read.delim(
    counts_file,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

metadata <- read.delim(
    metadata_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

if (!all(c("sample_id", "condition") %in% colnames(metadata))) {
    stop("Metadata must contain sample_id and condition columns.")
}

if (anyDuplicated(rownames(counts_df))) {
    stop("Duplicate gene IDs detected.")
}

if (anyDuplicated(metadata$sample_id)) {
    stop("Duplicate sample IDs detected.")
}

if (!setequal(colnames(counts_df), metadata$sample_id)) {
    stop("Count matrix samples and metadata samples do not match.")
}

# Reorder metadata to match count matrix columns
metadata <- metadata[
    match(colnames(counts_df), metadata$sample_id),
    ,
    drop = FALSE
]

# 2. Validate raw counts

count_matrix <- as.matrix(counts_df)

if (!is.numeric(count_matrix)) {
    stop("Count matrix contains non-numeric values.")
}

if (anyNA(count_matrix) || any(!is.finite(count_matrix))) {
    stop("Count matrix contains missing or non-finite values.")
}

if (any(count_matrix < 0)) {
    stop("Negative counts detected.")
}

if (any(count_matrix != floor(count_matrix))) {
    stop("Non-integer raw counts detected.")
}

storage.mode(count_matrix) <- "integer"

# 3. Define experimental design

metadata$condition <- factor(metadata$condition)

metadata$condition <- relevel(
    metadata$condition,
    ref = "DMSO_control"
)

rownames(metadata) <- metadata$sample_id

cat("\nSample distribution:\n")
print(table(metadata$condition))

if (any(table(metadata$condition) < 2)) {
    stop("At least two samples per condition are required for this workflow.")
}

# 4. Create DESeq2 dataset

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~ condition
)

# Prefilter very low-count features
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

cat("\nGenes before filtering:", nrow(count_matrix), "\n")
cat("Genes after filtering:", nrow(dds), "\n")

if (nrow(dds) == 0) {
    stop("No genes remain after filtering.")
}

# 5. Run DESeq2

cat("\nRunning DESeq2...\n")

dds <- DESeq(dds)

# Shrink Clioquinol vs DMSO log2 fold changes
res_cq_shrunk <- lfcShrink(
    dds,
    coef = "condition_Clioquinol_vs_DMSO_control",
    type = "normal"
)

# Export shrunken differential expression results
shrunk_df <- as.data.frame(res_cq_shrunk)
shrunk_df$gene_id <- rownames(shrunk_df)

write.table(
    shrunk_df,
    file = file.path(output_dir, "Clioquinol_vs_DMSO_shrunken.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\nShrunken results exported successfully.\n")
cat("\nAvailable model coefficients:\n")
print(resultsNames(dds))

# 6. Primary comparison: Active DHPM-thione vs DMSO

contrast <- c(
    "condition",
    "Active_DHPM_thione",
    "DMSO_control"
)

res <- results(
    dds,
    contrast = contrast,
    alpha = 0.05
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

res_df <- res_df[
    order(res_df$padj, na.last = TRUE),
    c(
        "gene_id",
        "baseMean",
        "log2FoldChange",
        "lfcSE",
        "stat",
        "pvalue",
        "padj"
    )
]

write.table(
    res_df,
    file.path(output_dir, "differential_expression.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 7. Export normalized counts

normalized <- counts(dds, normalized = TRUE)

normalized_df <- data.frame(
    gene_id = rownames(normalized),
    normalized,
    check.names = FALSE
)

write.table(
    normalized_df,
    file.path(output_dir, "normalized_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 8. QC summary

qc <- data.frame(
    sample_id = colnames(dds),
    condition = as.character(colData(dds)$condition),
    raw_library_size = colSums(counts(dds)),
    size_factor = sizeFactors(dds)
)

write.table(
    qc,
    file.path(output_dir, "qc_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 9. Variance-stabilizing transformation

vsd <- vst(dds, blind = TRUE)
vst_matrix <- assay(vsd)

pca <- prcomp(t(vst_matrix), scale. = FALSE)

# Export PCA loadings (gene contributions to each principal component)
pca_loadings <- as.data.frame(pca$rotation)
pca_loadings$gene_id <- rownames(pca_loadings)

write.table(
    pca_loadings,
    file = file.path(output_dir, "pca_loadings.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export PCA coordinates for reproducibility
pca_scores <- as.data.frame(pca$x)
pca_scores$sample_id <- rownames(pca_scores)
pca_scores$condition <- as.character(colData(vsd)$condition)

write.table(
    pca_scores,
    file.path(output_dir, "pca_coordinates.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export pairwise sample distances
distance_matrix <- as.matrix(dist(t(vst_matrix)))

upper <- which(upper.tri(distance_matrix), arr.ind = TRUE)

distance_table <- data.frame(
    sample1 = rownames(distance_matrix)[upper[, 1]],
    sample2 = colnames(distance_matrix)[upper[, 2]],
    distance = distance_matrix[upper]
)

distance_table$condition1 <- as.character(
    metadata[distance_table$sample1, "condition"]
)
distance_table$condition2 <- as.character(
    metadata[distance_table$sample2, "condition"]
)

distance_table$same_condition <-
    distance_table$condition1 == distance_table$condition2

write.table(
    distance_table,
    file.path(output_dir, "pairwise_sample_distances.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export sample correlation matrix
correlation_matrix <- cor(vst_matrix, method = "pearson")

write.table(
    correlation_matrix,
    file.path(output_dir, "sample_correlations.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)


# PCA

pca_variance <- (pca$sdev^2) / sum(pca$sdev^2)

png(
    file.path(output_dir, "pca.png"),
    width = 1200,
    height = 900,
    res = 150
)

condition <- colData(vsd)$condition
group_colors <- as.integer(condition)

plot(
    pca$x[, 1],
    pca$x[, 2],
    col = group_colors,
    pch = 19,
    cex = 1.8,
    xlab = paste0("PC1 (", round(100 * pca_variance[1], 1), "%)"),
    ylab = paste0("PC2 (", round(100 * pca_variance[2], 1), "%)"),
    main = "GSE99884: PCA"
)

text(
    pca$x[, 1],
    pca$x[, 2],
    labels = colnames(vsd),
    pos = 3,
    cex = 0.7
)

legend(
    "topright",
    legend = levels(condition),
    col = seq_along(levels(condition)),
    pch = 19,
    cex = 0.7
)

dev.off()

# 10. Sample distance heatmap

sample_dist <- as.matrix(
    dist(t(vst_matrix))
)

png(
    file.path(output_dir, "sample_distance.png"),
    width = 1200,
    height = 1000,
    res = 150
)

heatmap(
    sample_dist,
    Rowv = NA,
    Colv = NA,
    scale = "none",
    margins = c(10, 10),
    main = "Sample-to-sample distances"
)

dev.off()

# 11. Dispersion plot

png(
    file.path(output_dir, "dispersion.png"),
    width = 1200,
    height = 900,
    res = 150
)

plotDispEsts(dds)

dev.off()

# 12. MA plot

png(
    file.path(output_dir, "ma_plot.png"),
    width = 1200,
    height = 900,
    res = 150
)

plotMA(
    res,
    alpha = 0.05,
    main = "Active DHPM-thione vs DMSO"
)

dev.off()

# 13. Volcano plot

valid <- !is.na(res_df$log2FoldChange) &
         !is.na(res_df$padj)

volcano <- res_df[valid, ]

volcano$minus_log10_padj <- -log10(
    pmax(volcano$padj, .Machine$double.xmin)
)

significant <- volcano$padj < 0.05

png(
    file.path(output_dir, "volcano.png"),
    width = 1200,
    height = 900,
    res = 150
)

plot(
    volcano$log2FoldChange,
    volcano$minus_log10_padj,
    pch = 19,
    cex = 0.5,
    col = ifelse(significant, "red", "grey"),
    xlab = "Log2 fold change",
    ylab = "-Log10 adjusted p-value",
    main = "Active DHPM-thione vs DMSO"
)

abline(v = c(-1, 1), lty = 2)
abline(h = -log10(0.05), lty = 2)

dev.off()

# 14. Additional treatment comparisons

comparisons <- list(
    Active_vs_Inactive = c(
        "condition",
        "Active_DHPM_thione",
        "Inactive_analogue"
    ),
    Clioquinol_vs_DMSO = c(
        "condition",
        "Clioquinol",
        "DMSO_control"
    ),
    Inactive_vs_DMSO = c(
        "condition",
        "Inactive_analogue",
        "DMSO_control"
    )
)

for (comparison_name in names(comparisons)) {

    comparison_results <- results(
        dds,
        contrast = comparisons[[comparison_name]],
        alpha = 0.05
    )

    comparison_df <- as.data.frame(comparison_results)
    comparison_df$gene_id <- rownames(comparison_df)

    comparison_df <- comparison_df[
        order(comparison_df$padj, na.last = TRUE),
    ]

    write.table(
        comparison_df,
        file.path(
            output_dir,
            paste0(comparison_name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

# 15. Summary

capture.output(
    summary(res),
    file = file.path(output_dir, "analysis_summary.txt")
)

capture.output(
    sessionInfo(),
    file = file.path(output_dir, "session_info.txt")
)

cat("\n====================================\n")
cat("ANALYSIS COMPLETED\n")
cat("====================================\n")

cat("Genes tested:", sum(!is.na(res$padj)), "\n")
cat("Significant genes (FDR < 0.05):",
    sum(res$padj < 0.05, na.rm = TRUE), "\n")

cat("Results saved to:", output_dir, "\n")
