#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:4) stop("Usage: extract_seurat_marker_expression.R <processed.rds> <gene> <output.tsv.gz> [object_version]")
if (!requireNamespace("Seurat", quietly = TRUE)) stop("Seurat is required to extract normalized marker expression.")
object_path <- normalizePath(args[[1]], mustWork = TRUE)
gene <- args[[2]]
output_path <- path.expand(args[[3]])
check_version <- function() {
  if (length(args) < 4L || !nzchar(args[[4]])) return()
  info <- file.info(object_path, extra_cols = FALSE)
  version <- sprintf("%.0f:%.6f:%.6f", info$size, as.numeric(info$mtime), as.numeric(info$ctime))
  if (!identical(version, args[[4]])) stop("The checkpoint changed. Select the marker again to use the new object.")
}
check_version()
obj <- readRDS(object_path)
if (is.list(obj) && inherits(obj$object, "Seurat")) obj <- obj$object
if (!inherits(obj, "Seurat")) stop("Processed RDS is not a Seurat object.")

# FetchData(layer = "data") is not portable across Seurat v4/v5 and can fail
# for an otherwise valid legacy Assay. Read the normalized expression matrix
# directly, trying the current v5 layer interface and the v4 slot interface.
# Prefer SCT when it has normalized data, then reliably fall back to RNA.
assays <- unique(c(if ("SCT" %in% names(obj@assays)) "SCT", "RNA", names(obj@assays)))
read_normalized_matrix <- function(object, assay_name) {
  # Seurat v5 can retain one normalized data layer per input/sample after a
  # merge. GetAssayData deliberately refuses that ambiguous multi-layer
  # assay, so join the normalized layers before extracting one gene.
  layers <- tryCatch(SeuratObject::Layers(object[[assay_name]]), error = function(e) character(0))
  data_layers <- grep("^data($|\\.)", layers, value = TRUE)
  if (length(data_layers) > 1L) {
    object <- tryCatch(
      SeuratObject::JoinLayers(object, assay = assay_name, layers = "data", new = "data"),
      error = function(e) object
    )
  }
  attempts <- list(
    function() Seurat::GetAssayData(object, assay = assay_name, layer = "data"),
    function() Seurat::GetAssayData(object, assay = assay_name, slot = "data"),
    function() SeuratObject::LayerData(object[[assay_name]], layer = "data")
  )
  for (attempt in attempts) {
    value <- tryCatch(attempt(), error = function(e) NULL)
    if (!is.null(value) && nrow(value) > 0L && ncol(value) > 0L) return(value)
  }
  NULL
}

expression <- NULL
cells <- character(0)
used_assay <- ""
for (assay in assays) {
  if (!assay %in% names(obj@assays) || !gene %in% rownames(obj[[assay]])) next
  matrix <- read_normalized_matrix(obj, assay)
  if (is.null(matrix) || !gene %in% rownames(matrix)) next
  expression <- as.numeric(matrix[gene, , drop = TRUE])
  cells <- colnames(matrix)
  used_assay <- assay
  break
}
if (is.null(expression) || !length(cells)) {
  stop("Normalized data could not be read for gene ", gene, " from the available Seurat assays.")
}
if (length(expression) != length(cells)) stop("Normalized expression length does not match the cell barcodes.")
result <- data.frame(cell = cells, expression = expression, stringsAsFactors = FALSE)
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
publish <- function() {
  temporary <- tempfile(".marker-", tmpdir = dirname(output_path), fileext = ".tsv.gz")
  on.exit(unlink(temporary))
  connection <- gzfile(temporary, open = "wt")
  tryCatch(utils::write.table(result, connection, sep = "\t", row.names = FALSE, quote = FALSE),
    finally = close(connection))
  check_version()
  if (!file.rename(temporary, output_path)) stop("Could not publish marker expression: ", output_path)
}
publish()
