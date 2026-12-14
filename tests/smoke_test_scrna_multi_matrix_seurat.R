#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
pipeline <- file.path(repo, "scripts_DoNotTouch", "singleCellRNAseq", "scrna_pipeline_seurat.R")
stopifnot(file.exists(pipeline), requireNamespace("Seurat", quietly = TRUE), requireNamespace("harmony", quietly = TRUE))

work <- tempfile("codespring-scrna-multimatrix-")
dir.create(work, recursive = TRUE)
on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)

set.seed(42)
genes <- c(paste0("Gene", seq_len(296)), "MT-Co1", "MT-Co2", "Rpl1", "Rps1")
write_10x <- function(sample_id, batch_shift) {
  path <- file.path(work, sample_id)
  dir.create(path)
  n <- 120L
  counts <- matrix(rpois(length(genes) * n, lambda = 0.8), nrow = length(genes), dimnames = list(genes, paste0("BC", seq_len(n), "-1")))
  counts[1:20, 1:60] <- counts[1:20, 1:60] + rpois(20 * 60, 2)
  counts[21:40, 61:120] <- counts[21:40, 61:120] + rpois(20 * 60, 2)
  counts[41:70, ] <- counts[41:70, ] + batch_shift
  counts <- rbind(counts, Antibody1 = 50)
  types <- c(rep("Gene Expression", length(genes)), "Antibody Capture")
  if (batch_shift) {
    path <- file.path(path, "filtered_feature_bc_matrix.h5")
    h5 <- hdf5r::H5File$new(path, "w")
    group <- h5$create_group("matrix")
    features <- group$create_group("features")
    sparse <- as(counts, "dgCMatrix")
    group[["data"]] <- sparse@x
    group[["indices"]] <- sparse@i
    group[["indptr"]] <- sparse@p
    group[["shape"]] <- dim(sparse)
    group[["barcodes"]] <- colnames(counts)
    features[["name"]] <- rownames(counts)
    features[["feature_type"]] <- types
    h5$close_all()
    return(path)
  }
  Matrix::writeMM(Matrix(counts, sparse = TRUE), file.path(path, "matrix.mtx"))
  stream <- gzfile(file.path(path, "features.tsv.gz"), "wt")
  utils::write.table(data.frame(id = seq_len(nrow(counts)), gene = rownames(counts), type = types), stream, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
  close(stream)
  writeLines(colnames(counts), file.path(path, "barcodes.tsv"))
  path
}

paths <- c(write_10x("sample_A", 0), write_10x("sample_B", 0), write_10x("sample_C", 1))
manifest <- data.frame(sample_id = c("sample_A", "sample_B", "sample_C"), capture_id = c("capture_1", "capture_1", "capture_2"), input_path = paths, condition = c("control", "treated", "treated"), technical_batch = c("run_1", "run_1", "run_2"))
manifest_path <- file.path(work, "samples.tsv")
utils::write.table(manifest, manifest_path, sep = "\t", row.names = FALSE, quote = FALSE)

params <- data.frame(
  key = c("normalization", "integration", "batch_column", "cluster_resolution", "min_features", "min_counts", "max_features", "max_percent_mt", "n_pcs", "min_cells_per_gene", "doublet_method", "doublet_rate", "remove_doublets", "seed", "harmony_theta", "harmony_lambda", "harmony_max_iter"),
  value = c("lognormalize", "harmony", "technical_batch", "0.4", "10", "0", "0", "100", "10", "1", "none", "0", "false", "1234", "2", "1", "20")
)
params_path <- file.path(work, "params.tsv")
utils::write.table(params, params_path, sep = "\t", row.names = FALSE, quote = FALSE)
out <- file.path(work, "output")

status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(pipeline, manifest_path, out, params_path, "all")))
stopifnot(status == 0L)
expected <- c(
  "_COMPLETE", "_STAGE_PREPROCESS_COMPLETE", "_STAGE_CLUSTER_COMPLETE",
  "figures/02_preintegration_umap_sample.png", "figures/02_preintegration_umap_batch.png",
  "tables/preintegration_umap_coordinates.tsv", "tables/umap_coordinates.tsv", "tables/qc_recommended_thresholds.tsv",
  "objects/processed_seurat.rds"
)
stopifnot(all(file.exists(file.path(out, expected))))
qc_recommended <- utils::read.delim(file.path(out, "tables", "qc_recommended_thresholds.tsv"), check.names = FALSE)
stopifnot(
  NROW(qc_recommended) == 4L,
  identical(qc_recommended$sample_id[[1]], "Recommended global"),
  all(c("min_features", "min_counts", "max_features", "max_percent_mt", "recommendation_basis") %in% names(qc_recommended)),
  all(qc_recommended$max_percent_mt >= 5 & qc_recommended$max_percent_mt <= 50)
)
pre <- utils::read.delim(file.path(out, "tables", "preintegration_umap_coordinates.tsv"), check.names = FALSE)
final <- utils::read.delim(file.path(out, "tables", "umap_coordinates.tsv"), check.names = FALSE)
stopifnot(NROW(pre) == 360L, NROW(final) == 360L, all(c("sample_id", "condition", "technical_batch") %in% names(pre)))
doublets <- utils::read.delim(file.path(out, "tables", "doublet_summary_by_capture.tsv"), check.names = FALSE)
stopifnot(NROW(doublets) == 2L, identical(sort(doublets$capture_id), c("capture_1", "capture_2")), is.na(doublets$expected_doublet_rate[doublets$capture_id == "capture_1"]))
obj <- readRDS(file.path(out, "objects", "processed_seurat.rds"))
record <- utils::read.delim(file.path(out, "tables", "cluster_methods.tsv"))
stopifnot(record$engine == "Seurat", record$engine_version == as.character(packageVersion("Seurat")),
  record$normalization == "lognormalize", record$integration == "harmony", record$batch_key == "technical_batch",
  record$n_features == nrow(SeuratObject::Loadings(obj[["pca"]])), record$graph_dimensions == 10,
  record$algorithm == "Louvain", record$resolution == 0.4, record$umap_seed == 1234)
stopifnot("harmony" %in% names(obj@reductions), "umap" %in% names(obj@reductions), NROW(obj) == length(genes))

# The interactive dashboard queries this reusable object for one normalized
# marker at a time; verify that extraction also works for merged v5 layers.
extractor <- file.path(repo, "scripts_DoNotTouch", "singleCellRNAseq", "extract_seurat_marker_expression.R")
marker_cache <- file.path(work, "marker_expression.tsv.gz")
marker_status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(extractor, file.path(out, "objects", "processed_seurat.rds"), "Gene1", marker_cache)))
marker_values <- utils::read.delim(gzfile(marker_cache), check.names = FALSE)
stopifnot(marker_status == 0L, NROW(marker_values) == 360L, all(c("cell", "expression") %in% names(marker_values)))

# One reference can be compared with multiple selected metadata groups in one
# differential-expression submission.  Each contrast must retain its own
# result directory and manifest row.
de_params <- rbind(
  params,
  data.frame(
    key = c("de_group_column", "de_reference", "de_references", "de_comparison", "de_comparisons", "de_comparison_mode", "de_annotation_column", "de_annotation_values", "de_annotation_mode", "de_method"),
    value = c("sample_id", "sample_A", "sample_A||sample_B", "sample_C", "sample_C", "separate", "condition", "control||treated", "combined", "cell"),
    stringsAsFactors = FALSE
  )
)
utils::write.table(de_params, params_path, sep = "\t", row.names = FALSE, quote = FALSE)
de_status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(pipeline, manifest_path, out, params_path, "differential")))
stopifnot(de_status == 0L)
de_jobs <- utils::read.delim(file.path(out, "tables", "differential_jobs.tsv"), check.names = FALSE)
stopifnot(NROW(de_jobs) == 1L, identical(de_jobs$reference, "sample_A, sample_B"), identical(de_jobs$comparison, "sample_C"), all(de_jobs$annotation_value == "control, treated"), all(file.exists(de_jobs$cell_result_file)))

# Anchor integration must group the two inputs from run_1 into one integration
# unit instead of incorrectly correcting sample_A and sample_B apart.
params$value[params$key == "integration"] <- "rpca"
utils::write.table(params, params_path, sep = "\t", row.names = FALSE, quote = FALSE)
out_rpca <- file.path(work, "output_rpca")
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(pipeline, manifest_path, out_rpca, params_path, "all")))
stopifnot(status == 0L, file.exists(file.path(out_rpca, "_COMPLETE")))
pre_state <- readRDS(file.path(out_rpca, "checkpoints", "03_preprocessed_seurat.rds"))
stopifnot(length(pre_state$objects) == 2L, identical(sort(names(pre_state$objects)), c("run_1", "run_2")))
rpca_obj <- readRDS(file.path(out_rpca, "objects", "processed_seurat.rds"))
record <- utils::read.delim(file.path(out_rpca, "tables", "cluster_methods.tsv"))
stopifnot(record$integration == "rpca", record$batch_key == "technical_batch")
stopifnot(all(c("counts", "data") %in% SeuratObject::Layers(rpca_obj[["RNA"]])))

# Exercise the real capture-aware automatic-rate path when scDblFinder is
# available (the official cluster Seurat module includes it).
if (requireNamespace("scDblFinder", quietly = TRUE)) {
  params$value[params$key == "doublet_method"] <- "scdblfinder"
  params$value[params$key == "doublet_rate"] <- "0"
  params$value[params$key == "remove_doublets"] <- "false"
  utils::write.table(params, params_path, sep = "\t", row.names = FALSE, quote = FALSE)
  out_doublet <- file.path(work, "output_doublet")
  inspect_status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(pipeline, manifest_path, out_doublet, params_path, "inspect")))
  qc_status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(pipeline, manifest_path, out_doublet, params_path, "qc")))
  stopifnot(inspect_status == 0L, qc_status == 0L)
  capture_summary <- utils::read.delim(file.path(out_doublet, "tables", "doublet_summary_by_capture.tsv"), check.names = FALSE)
  capture_calls <- utils::read.delim(file.path(out_doublet, "tables", "doublet_calls.tsv"), check.names = FALSE)
  stopifnot(NROW(capture_summary) == 2L, all(capture_summary$rate_source == "automatic"), all(c("sample_id", "capture_id") %in% names(capture_calls)))
}
cat("MULTI_MATRIX_SEURAT_HARMONY_OK\n")
