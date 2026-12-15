#!/usr/bin/env Rscript
if (!all(vapply(c("Seurat", "ggplot2"), requireNamespace, logical(1), quietly = TRUE))) {
  message("Cell-level DE heatmap test skipped: Seurat runtime unavailable.")
  quit(save = "no", status = 0L)
}
suppressPackageStartupMessages(library(Seurat))
repo <- normalizePath(if (length(commandArgs(TRUE))) commandArgs(TRUE)[[1L]] else ".")
script <- file.path(repo, "scripts_DoNotTouch", "singleCellRNAseq", "scrna_pipeline_seurat.R")
helpers <- new.env(parent = globalenv())
for (expr in parse(file = script)) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) && is.symbol(expr[[2L]]) &&
      as.character(expr[[2L]]) %in% c("assay_layers_safe", "save_cell_level_de_plots")) eval(expr, helpers)
}
set.seed(42)
counts <- matrix(rpois(8 * 105, 3), nrow = 8,
  dimnames = list(paste0("Gene", seq_len(8)), paste0("Cell", seq_len(105))))
obj <- NormalizeData(CreateSeuratObject(counts), verbose = FALSE)
obj$group <- rep(c("B cells", "CD8 T"), c(53L, 52L))
de <- data.frame(gene = rownames(obj), avg_log2FC = seq(-1, 1, length.out = 8),
  p_val_adj = seq(0.001, 0.1, length.out = 8))
plots <- tempfile("cell-level-de-")
dir.create(plots)
for (n in c(8L, 1L)) {
  helpers$save_cell_level_de_plots(obj, head(de, n), "group", "CD8 T", "B cells", as.character(n), plots)
  files <- file.path(plots, paste0(c("volcano", "heatmap"), "__cell_level_Wilcoxon__", n, ".png"))
  for (path in files) stopifnot(file.size(path) > 2000,
    identical(readBin(path, "raw", n = 8L), as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
}
cat("Cell-level DE figures generated for multiple genes and a single gene.\n")

script <- file.path(repo, "scripts_DoNotTouch", "singleCellRNAseq", "scrna_pseudobulk_deseq2.R")
for (expr in parse(file = script)) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) && identical(expr[[2]], as.name("save_pseudobulk_de_plots"))) eval(expr, helpers)
}
design <- data.frame(sample_id = paste0("S", 1:6), group = rep(c("Control", "Treatment"), 3))
bulk <- as.data.frame(matrix(1:48, nrow = 8, dimnames = list(rownames(obj), design$sample_id)))
result <- data.frame(gene = rownames(bulk), log2FoldChange = de$avg_log2FC, padj = de$p_val_adj)
for (n in c(8L, 1L)) {
  helpers$save_pseudobulk_de_plots(head(result, n), bulk, design, "Treatment", "Control", as.character(n), plots)
  path <- file.path(plots, paste0("heatmap__pseudobulk_DESeq2__", n, ".png"))
  stopifnot(file.size(path) > 2000, identical(readBin(path, "raw", n = 8L), as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
}
cat("Pseudobulk heatmaps retain sample and gene dimensions for multiple genes and a single gene.\n")

# A cell-only rerun must publish its own manifest, even after a pseudobulk run.
tables <- file.path(plots, "tables")
dir.create(tables)
manifest <- file.path(tables, "differential_results_manifest.tsv")
jobs <- file.path(tables, "differential_jobs.tsv")
writeLines(c("comparison\tcell_result_file", "previous\told.tsv"), manifest)
writeLines(c("comparison\tcell_result_file", "current\tcell_level_Wilcoxon__current.tsv"), jobs)
params <- file.path(plots, "parameters.tsv")
writeLines(c("key\tvalue", "de_method\tcell"), params)
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, plots, params)))
stopifnot(status == 0, identical(readLines(manifest), readLines(jobs)))
