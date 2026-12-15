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
