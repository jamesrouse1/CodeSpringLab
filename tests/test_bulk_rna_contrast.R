# Exercise the production DESeq2 worker with a batch-balanced contrast.
# Run with Rscript tests/test_bulk_rna_contrast.R from CodeSpringLab.
local({
  root <- tempfile("rna-contrast-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  set.seed(72)
  sample <- paste0("S", 1:8)
  condition <- rep(c("Control", "Treated"), each = 4)
  gene <- paste0("GENE", 1:360)
  mu <- matrix(rep(runif(360, 20, 110), 8), 360, 8)
  mu[1:40, 5:8] <- 6 * mu[1:40, 5:8]
  mu[41:80, 1:4] <- 6 * mu[41:80, 1:4]
  mat <- matrix(rnbinom(length(mu), mu = mu, size = 14), 360, 8, dimnames = list(gene, sample))
  write_tsv <- function(x, name) write.table(x, file.path(root, name), sep = "\t", quote = FALSE, row.names = FALSE)
  design <- data.frame(sample, batch = rep(c("A", "B"), 4), condition, filename = sample)
  write_tsv(data.frame(Geneid = gene, mat), "counts.txt")
  worker <- normalizePath("scripts_DoNotTouch/DESeq2/DESeq2.R")
  run <- function(design) {
    write_tsv(design, "design.txt")
    system2(file.path(R.home("bin"), "Rscript"),
            c(shQuote(worker), shQuote(file.path(root, "counts.txt")), shQuote(file.path(root, "design.txt")),
              shQuote(root), "Control", "Treated", "NoRedundant"), stdout = file.path(root, "run.log"), stderr = file.path(root, "run.log"))
  }
  stopifnot(run(design[8:1, ]) == 0L)
  results <- read.delim(file.path(root, "DEG_Treated_vs_Control(ref).txt"), row.names = 1)
  record <- read.delim(file.path(root, "DEG_Treated_vs_Control(ref).txt.methods.tsv"))
  stopifnot(identical(record$model, "~batch + condition"), record$n_comparison == 4, record$n_reference == 4,
            record$minimum_total == 10L, record$fdr == .05, record$deseq2_version == as.character(packageVersion("DESeq2")))
  stopifnot(nrow(results) == length(gene), median(results[gene[1:40], "stat"]) > 0,
            median(results[gene[41:80], "stat"]) < 0, all(results[gene[1:80], "padj"] < .05))
  all_vst <- readRDS(file.path(root, "pca_vst_all_samples.rds"))
  contrast_vst <- readRDS(file.path(root, "pca_vst_Treated_vs_Control(ref).rds"))
  stopifnot(identical(colnames(all_vst), rev(sample)), identical(dimnames(all_vst), dimnames(contrast_vst)),
            is.numeric(all_vst), all(is.finite(all_vst)))
  stopifnot(run(transform(design, batch = ifelse(condition == "Control", "A", "B"))) != 0L,
            any(grepl("confounded", readLines(file.path(root, "run.log")))))
  design$sample[1] <- "missing"
  stopifnot(run(design) != 0L, any(grepl("missing from the count matrix", readLines(file.path(root, "run.log")))))
})
message("Bulk RNA contrast, sample matching and confounded-design checks passed.")
