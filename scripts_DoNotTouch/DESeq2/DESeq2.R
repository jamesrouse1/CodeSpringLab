library(DESeq2)
library(ggplot2)
library(ggrepel)

args <- commandArgs(trailingOnly = TRUE)
outpath <- args[3]
reference <- args[4]
comparison <- args[5]
# The standardized matrix uses Geneid, which may contain numeric-looking identifiers.
count_header <- names(read.delim(args[1], nrows = 0L, check.names = FALSE))
column_types <- if (length(count_header) > 1L) c("character", rep(NA, length(count_header) - 1L)) else NA
counts_in <- read.delim(args[1], colClasses = column_types, check.names = FALSE, row.names = NULL)
if (ncol(counts_in) < 2L) counts_in <- read.table(args[1], header = TRUE, check.names = FALSE, row.names = NULL)
ids <- trimws(as.character(counts_in[[1]]))
counts_in <- counts_in[-1]
if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(names(counts_in))) stop("Gene identifiers and unique sample columns are required.")
if (!all(vapply(counts_in, is.numeric, logical(1)))) stop("Supply raw integer counts for every sample.")
mat <- as.matrix(counts_in)
if (any(!is.finite(mat) | mat < 0 | mat != floor(mat))) stop("Counts must be finite, nonnegative integers.")
mat <- rowsum(mat, ids, reorder = FALSE)

meta <- read.delim(args[2], colClasses = "character", check.names = FALSE)
samples <- trimws(meta[[1]])
if (anyNA(samples) || any(!nzchar(samples)) || anyDuplicated(samples)) stop("Sample names must be unique and nonempty.")
missing <- setdiff(samples, colnames(mat))
if (length(missing)) stop("Design samples missing from the count matrix: ", paste(missing, collapse = ", "))
rownames(meta) <- samples
meta <- meta[setdiff(names(meta)[-1], c("filename", args[6]))]
meta[] <- lapply(meta, function(x) factor(trimws(x)))
candidate <- names(meta)[vapply(meta, function(x) all(c(reference, comparison) %in% levels(x)), logical(1))]
if (length(args) >= 8L) candidate <- intersect(args[8], candidate)
if (length(candidate) != 1L || reference == comparison) stop("Specify two distinct conditions in one identifiable comparison column.")
# Use syntactic model terms even when spreadsheet headers contain spaces.
condition <- make.names(names(meta), unique = TRUE)[match(candidate[[1]], names(meta))]
names(meta) <- make.names(names(meta), unique = TRUE)
design_data <- droplevels(meta[meta[[condition]] %in% c(comparison, reference), , drop = FALSE])
if (anyNA(design_data) || any(vapply(design_data, function(x) "" %in% levels(x), logical(1)))) stop("Model variables contain missing values.")
if (any(table(design_data[[condition]]) < 2L)) stop("Include at least two independent biological samples per condition.")
design_data[[condition]] <- relevel(design_data[[condition]], ref = reference)
varying <- vapply(design_data, nlevels, integer(1)) > 1L
model <- reformulate(names(design_data)[varying])
mm <- model.matrix(model, design_data)
if (qr(mm)$rank != ncol(mm) || nrow(mm) <= ncol(mm)) stop("The selected model is confounded or has no residual degrees of freedom. Review the design variables.")
minimum_total <- 10L
fdr_cutoff <- 0.05
make_dds <- function(metadata, formula) {
  x <- mat[, rownames(metadata), drop = FALSE]
  if (any(colSums(x) == 0)) stop("One or more samples have zero total counts.")
  keep <- rowSums(x) >= minimum_total
  if (sum(keep) < 2L) stop("Fewer than two genes pass the total count filter (10).")
  DESeqDataSetFromMatrix(x[keep, , drop = FALSE], metadata, formula)
}
dds <- DESeq(make_dds(design_data, model), sfType = "ratio", test = "Wald")
coef_name <- make.names(paste(condition, comparison, "vs", reference, sep = "_"))
res <- results(dds, contrast = c(condition, comparison, reference), alpha = fdr_cutoff, pAdjustMethod = "BH")
shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm")
tab <- as.data.frame(res)
tab$MLE_log2FoldChange <- res$log2FoldChange
tab$MLE_lfcSE <- res$lfcSE
tab$log2FoldChange <- shrunk$log2FoldChange
tab$lfcSE <- shrunk$lfcSE
tab <- tab[order(tab$padj, tab$pvalue, na.last = TRUE), , drop = FALSE]
suffix <- paste0(comparison, "_vs_", reference, "(ref)")
output <- function(prefix, ext) file.path(outpath, paste0(prefix, "_", suffix, ext))

# VST uses the full dispersion trend and also works with fewer than 1000 genes.
write_pca <- function(transformed, columns, prefix, suffix = "") {
  for (col in columns) {
    coords <- plotPCA(transformed, intgroup = col, returnData = TRUE)
    variance <- 100 * attr(coords, "percentVar")
    group_count <- length(unique(coords[[col]]))
    colors <- c("#2563a6", "#c2413a", "#17806d", "#7950a6", "#9c6417", "#8f4967", "#527485", "#52525b")
    if (group_count > length(colors)) colors <- c(colors, grDevices::hcl.colors(group_count - length(colors), "Dark 3"))
    fig <- ggplot(coords, aes(PC1, PC2, colour = .data[[col]])) +
      geom_point(size = 3) +
      geom_text_repel(aes(label = name), colour = "#334155", size = 3, seed = 8) +
      scale_colour_manual(values = head(colors, group_count)) + coord_equal() +
      labs(title = "Sample variation", subtitle = sprintf("%d samples · variance-stabilized counts", nrow(coords)),
           x = sprintf("PC1 (%.1f%%)", variance[1]), y = sprintf("PC2 (%.1f%%)", variance[2]), colour = col) +
      theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
    ggsave(file.path(outpath, paste0(prefix, col, suffix, ".png")), fig, width = 7, height = 5.5, dpi = 300)
  }
}
save_pca_matrix <- function(transformed, path) {
  staging <- tempfile(".pca-vst-", tmpdir = dirname(path))
  on.exit(unlink(staging), add = TRUE)
  saveRDS(assay(transformed), staging)
  if (!file.rename(staging, path)) stop("Could not publish the PCA matrix: ", path)
}
contrast_vst <- varianceStabilizingTransformation(dds, blind = FALSE)
save_pca_matrix(contrast_vst, output("pca_vst", ".rds"))
write_pca(contrast_vst, names(design_data)[varying], "pca_", paste0("_", suffix))
all_samples_vst <- tryCatch(
  varianceStabilizingTransformation(make_dds(meta, ~1), blind = TRUE),
  error = function(error) {
    warning("Could not fit blind VST for all samples: ", conditionMessage(error))
    if (identical(rownames(meta), colnames(contrast_vst))) contrast_vst else NULL
  }
)
if (!is.null(all_samples_vst)) {
  save_pca_matrix(all_samples_vst, file.path(outpath, "pca_vst_all_samples.rds"))
  write_pca(all_samples_vst, names(meta)[vapply(meta, nlevels, integer(1)) > 1L], "pca_all_samples_")
}
norm <- as.data.frame(counts(dds, normalized = TRUE), check.names = FALSE)
write.table(data.frame(DESCRIPTION = "na", norm, check.names = FALSE), output("normalized_counts", ".txt"), sep = "\t", quote = FALSE, col.names = NA)

points <- tab[is.finite(tab$padj) & is.finite(tab$log2FoldChange), , drop = FALSE]
points$group <- ifelse(points$padj < .05 & abs(points$log2FoldChange) >= 1,
                       ifelse(points$log2FoldChange > 0, "Up", "Down"), "Other")
points$score <- -log10(pmax(points$padj, .Machine$double.xmin))
labels <- head(points[points$group != "Other", , drop = FALSE], 10)
volcano <- ggplot(points, aes(log2FoldChange, score)) +
  geom_hline(yintercept = -log10(.05), colour = "grey60", linetype = 2) +
  geom_vline(xintercept = c(-1, 1), colour = "grey60", linetype = 2) +
  geom_point(aes(colour = group), alpha = .7, size = 1.3) +
  geom_text_repel(data = labels, aes(label = rownames(labels)), size = 3, seed = 8) +
  scale_colour_manual(values = c(Down = "#21669a", Up = "#b74924", Other = "#acb6bc"),
                      breaks = c("Up", "Down")) +
  labs(title = paste(comparison, "vs", reference), subtitle = "Adjusted P < 0.05 and absolute log2 fold change ≥ 1",
       x = "Shrunken log2 fold change", y = "−log10 adjusted P", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(output("volcano", ".png"), volcano, width = 7, height = 5, dpi = 300)
png(output("MAplot", ".png"), units = "in", width = 6, height = 5, res = 300)
plotMA(shrunk, alpha = .05)
dev.off()
write.table(tab[!is.na(tab$padj) & tab$padj < fdr_cutoff, , drop = FALSE], output("DEG_fdr0.05", ".txt"), sep = "\t", quote = FALSE, col.names = NA)
methods_record <- data.frame(
  job_id = Sys.getenv("SLURM_JOB_ID"), comparison = comparison, reference = reference,
  n_comparison = sum(design_data[[condition]] == comparison), n_reference = sum(design_data[[condition]] == reference),
  model = paste(deparse(model), collapse = " "), minimum_total = minimum_total, fdr = fdr_cutoff,
  deseq2_version = as.character(packageVersion("DESeq2")), apeglm_version = as.character(packageVersion("apeglm"))
)
write.table(methods_record, paste0(output("DEG", ".txt"), ".methods.tsv"), sep = "\t", quote = TRUE, row.names = FALSE)
write.table(tab, output("DEG", ".txt"), sep = "\t", quote = FALSE, col.names = NA)
