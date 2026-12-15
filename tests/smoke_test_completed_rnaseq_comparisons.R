args <- commandArgs(trailingOnly = TRUE)
repo_root <- if (length(args)) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
root <- tempfile("csl-native-comparison-test-")
data_dir <- file.path(root, "data")
dir.create(file.path(data_dir, "deseq2"), recursive = TRUE)
dir.create(file.path(data_dir, "gseapy", "Treated_vs_Control", "Hallmark"), recursive = TRUE)
dir.create(file.path(data_dir, "manifest"), recursive = TRUE)
dir.create(file.path(data_dir, "star", "S1"), recursive = TRUE)

design_path <- file.path(data_dir, "manifest", "design_matrix.txt")
write.table(
  data.frame(
    sample = c("S1", "S2"),
    treatment = c("Control", "Treated"),
    filename = c("S1", "S2")
  ),
  design_path,
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
extra_genes <- sprintf("Gene%03d", seq_len(96))
write.table(data.frame(DESCRIPTION = "NA", S1 = c(4, 30, 20, 50, seq_along(extra_genes)),
                       S2 = c(48, 5, 21, 10, rev(seq_along(extra_genes))),
                       row.names = c(LETTERS[1:4], extra_genes)),
            file.path(data_dir, "deseq2", "normalized_counts_Treated_vs_Control(ref).txt"),
            sep = "\t", col.names = NA, quote = FALSE)
vst_fixture <- matrix(c(1, 4, 4, 6, 6, 1, 4.1, 2), ncol = 2L,
                      dimnames = list(LETTERS[1:4], c("S1", "S2")))
saveRDS(vst_fixture, file.path(data_dir, "deseq2", "pca_vst_all_samples.rds"))
writeLines(
  c("gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj\tMLE_log2FoldChange\tMLE_lfcSE",
    "A\t30\t2\t0.001\t0.01\t3\t1", "B\t30\t-1\t0.01\t0.05\t-2\t1",
    "C\t30\t0.5\t0.0001\t0.002\t1\t0.5", "D\t30\t-3\t0.02\tNA\t-4\t0.5"),
  file.path(data_dir, "deseq2", "DEG_Treated_vs_Control(ref).txt")
)
writeLines(
  c("Term,NES,NOM p-val,FDR q-val", "Pathway A,1.2,0.001,0.03", "Pathway B,-1.5,0.002,0.05"),
  file.path(data_dir, "gseapy", "Treated_vs_Control", "Hallmark", "report.gseapy.Hallmark.csv")
)
writeLines("synthetic STAR log", file.path(data_dir, "star", "S1", "S1_Log.final.out"))

config_path <- file.path(root, "config.R")
writeLines(c(
  sprintf("project_name <- %s", deparse("test")),
  sprintf("results_root <- %s", deparse(root)),
  sprintf("data_dir <- %s", deparse(data_dir)),
  sprintf("design_matrix_path <- %s", deparse(design_path)),
  sprintf("app_dir <- %s", deparse(file.path(repo_root, "scripts_DoNotTouch", "Shiny")))
), config_path)

old_config <- Sys.getenv("RNASEQ_SHINY_CONFIG", unset = NA_character_)
on.exit({
  if (is.na(old_config)) Sys.unsetenv("RNASEQ_SHINY_CONFIG") else Sys.setenv(RNASEQ_SHINY_CONFIG = old_config)
  unlink(root, recursive = TRUE, force = TRUE)
}, add = TRUE)
Sys.setenv(RNASEQ_SHINY_CONFIG = config_path)

app_env <- new.env(parent = globalenv())
sys.source(file.path(repo_root, "scripts_DoNotTouch", "Shiny", "app_server.R"), envir = app_env)

# The aggregate can predate later samples, and some imported projects have
# only the aggregate. Reading either layout must leave the project untouched.
star_test <- file.path(root, "aggregate_and_logs")
dir.create(star_test)
aggregate_path <- file.path(star_test, "summary_matrix.txt")
star_logs <- file.path(star_test, "star")
aggregate_lines <- c("metric\tS1\tS2", "Number of input reads\t7\t11")
writeLines(aggregate_lines, aggregate_path)
stopifnot(identical(app_env$read_star_qc(star_logs, aggregate_path)$S2, "11"))
for (id in c("S1", "S3")) {
  dir.create(file.path(star_logs, id), recursive = TRUE)
  writeLines("Number of input reads |\t23", file.path(star_logs, id, "Log.final.out"))
}
qc <- app_env$read_star_qc(star_logs, aggregate_path)
stopifnot(identical(qc$S1, "23"), identical(qc$S2, "11"), identical(qc$S3, "23"),
          identical(readLines(aggregate_path), aggregate_lines))
absent <- file.path(star_test, "missing_summary.txt")
stopifnot(identical(app_env$read_star_qc(star_logs, absent)$S3, "23"), !file.exists(absent))

count_test <- file.path(root, "mixed_counts")
feature_dir <- file.path(count_test, "featurecounts")
dir.create(file.path(feature_dir, "S2"), recursive = TRUE)
counts_path <- file.path(count_test, "count_matrix.txt")
qc_path <- file.path(count_test, "featurecounts_summary.txt")
writeLines(c("Geneid\tS1", "geneA\t5", "geneB\t0"), counts_path)
writeLines(c("Status\tS1", "Assigned\t5", "Unassigned\t1"), qc_path)
sample_counts <- file.path(feature_dir, "S2", "S2_counts.txt")
writeLines(c("Geneid\tbam", "geneB\t0", "geneA\t10"), sample_counts)
counts <- app_env$read_featurecounts_table(feature_dir, counts_path)
qc <- app_env$read_featurecounts_qc(feature_dir, qc_path, counts)
stopifnot(all(counts$S1 == c(5, 0)), all(counts$S2 == c(10, 0)),
          NROW(app_env$nonzero_count_rows(counts)) == 1L, qc$S2[qc$Status == "Assigned"] == 10)
writeLines(c("Status\tbam", "Assigned\t10", "Unassigned\t3"), paste0(sample_counts, ".summary"))
qc <- app_env$read_featurecounts_qc(feature_dir, qc_path, counts)
stopifnot(all(qc$S1 == c(5, 1)), all(qc$S2 == c(10, 3)),
          identical(readLines(counts_path), c("Geneid\tS1", "geneA\t5", "geneB\t0")))

stopifnot(
  NROW(app_env$completed_deseq_catalog) == 1L,
  identical(app_env$completed_deseq_catalog$compare_col[[1]], "treatment"),
  identical(app_env$completed_deseq_catalog$treatment[[1]], "Treated"),
  identical(app_env$completed_deseq_catalog$control[[1]], "Control"),
  NROW(app_env$completed_gsea_catalog) == 1L,
  identical(app_env$completed_gsea_catalog$compare_col[[1]], "treatment"),
  identical(app_env$completed_gsea_catalog$treatment[[1]], "Treated"),
  identical(app_env$completed_gsea_catalog$control[[1]], "Control"),
  all(c("Tool", "Sample", "File", "Size", "Modified", "Absolute path", "Copy path") %in% names(app_env$rna_result_files)),
  any(app_env$rna_result_files$Tool == "STAR" & app_env$rna_result_files$Sample == "S1" & app_env$rna_result_files$File == "S1_Log.final.out"),
  !any(grepl("/", app_env$rna_result_files$File, fixed = TRUE))
)
stopifnot(identical(app_env$rna_tool_label(
  c("fastqc_cutadapt", "fastqc", "counts", "counts", "star_summary", "deseq2_gene_name"),
  c("S1_fastqc.html", "S1_screen.html", "rsem_genes_matrix.txt", "kallisto_tpm_matrix.txt", "summary.tsv", "DEG_A_vs_B.txt")),
  c("FastQC", "FastQ Screen", "RSEM", "Kallisto", "STAR", "DESeq2")))

ui_text <- paste(as.character(app_env$ui), collapse = "\n")
server_text <- paste(deparse(body(app_env$server)), collapse = "\n")
stopifnot(
  grepl("download_selected_rna_file", ui_text, fixed = TRUE),
  grepl("export_volcano_download", ui_text, fixed = TRUE),
  grepl("export_heatmap_save", ui_text, fixed = TRUE),
  grepl("export_pca_dpi", ui_text, fixed = TRUE),
  grepl("Maximum pathways shown", ui_text, fixed = TRUE),
  !grepl("pca_features", ui_text, fixed = TRUE),
  grepl("rna-trigger-file-download", ui_text, fixed = TRUE),
  grepl("validated_rna_result_file", server_text, fixed = TRUE),
  grepl("confirm_delete_rna_file", server_text, fixed = TRUE),
  grepl("This cannot be undone", server_text, fixed = TRUE)
)

# Exercise the real reactive and export with opposing color and label cutoffs.
shiny::testServer(app_env$server, {
  check_comparison_figure <- function(id, inches) {
    prefix <- paste0("export_", id, "_")
    setting <- function(field, value) do.call(session$setInputs, setNames(list(value), paste0(prefix, field)))
    download <- function() output[[paste0(prefix, "download")]]
    setting("format", "png")
    setting("dpi", app_env$comparison_preview_ppi)
    preview <- output[[paste0("deg_", id, "_plot")]]
    stopifnot(all(c(preview$width, preview$height) == round(inches * app_env$comparison_preview_ppi)))
    png <- download()
    displayed <- jsonlite::base64_dec(sub("^data:image/png;base64,", "", preview$src))
    if (requireNamespace("png", quietly = TRUE)) {
      pixels <- png::readPNG(png)
      stopifnot(identical(png::readPNG(displayed), pixels), min(pixels) < 0.5)
    }
    setting("dpi", 300)
    header <- readBin(download(), "raw", 24)
    stopifnot(all(readBin(header[17:24], "integer", 2, size = 4, endian = "big") == round(inches * 300)))
    setting("format", "pdf")
    pdf <- download()
    stopifnot(identical(rawToChar(readBin(pdf, "raw", 4)), "%PDF"))
    if (nzchar(Sys.which("pdfinfo"))) {
      info <- system2("pdfinfo", shQuote(pdf), stdout = TRUE, env = "LC_ALL=C")
      page <- grep("^Page size:", info, value = TRUE)
      points <- as.numeric(strsplit(trimws(sub("^Page size:", "", page)), "[[:space:]]+")[[1]][c(1, 3)])
      stopifnot(any(grepl("^Pages:[[:space:]]+1$", info)), all(abs(points - 72 * inches) < 1))
    }
    setting("format", "png")
  }
  stopifnot(identical(unique(rna_files_filtered()$Tool), "STAR"))
  session$setInputs(rna_file_tool = "DESeq2", rna_file_sample = "S1")
  stopifnot(identical(unique(rna_files_filtered()$Tool), "DESeq2"), all(rna_files_filtered()$Sample == "Project-level"))
  session$setInputs(rna_file_tool = "GSEA", rna_file_kind = "Figures")
  stopifnot(!nrow(rna_files_filtered()))
  session$setInputs(rna_file_kind = "Tables")
  stopifnot(identical(rna_files_filtered()$File, "report.gseapy.Hallmark.csv"))
  saved_catalog <- rna_result_files_state()
  rna_result_files_state(saved_catalog[0, ])
  stopifnot(!length(rna_file_tools()), !nrow(rna_files_filtered()))
  rna_result_files_state(saved_catalog[saved_catalog$Tool == "STAR", ])
  stopifnot(identical(selected_rna_file_tool(), "STAR"), !nrow(rna_files_filtered()))
  session$setInputs(rna_file_kind = "All types")
  stopifnot(identical(rna_files_filtered()$Tool, "STAR"))
  rna_result_files_state(saved_catalog)
  session$setInputs(deg_compare_col = "treatment", deg_treatment = "Treated", deg_control = "Control")
  mle_columns <- c("MLE_log2FoldChange", "MLE_lfcSE")
  stopifnot(all(mle_columns %in% names(deg_raw_df())), !any(mle_columns %in% names(deg_df())),
    all(c("log2FoldChange", "pvalue", "padj") %in% names(deg_df())))

  session$setInputs(main_tabs = "Plots", plot_subtab = "Volcano", plot_compare_col = "treatment",
                    plot_treatment = "Treated", plot_control = "Control", volcano_p_col = "padj",
                    volcano_p_cutoff = 0.05, volcano_lfc_cutoff = 1,
                    volcano_label_mode = "top", volcano_label_p_cutoff = 0.002,
                    volcano_label_lfc_cutoff = 0.5, volcano_max_labels = 1)
  state <- volcano_plot_state()
  stopifnot(identical(state$plot_df$status, c("Up", "Down", "Other")),
            identical(state$plot_df$gene_label[state$label_rows], "C"))
  session$setInputs(volcano_p_cutoff = 0, volcano_lfc_cutoff = 0, volcano_label_p_cutoff = 0.05, volcano_max_labels = 2)
  state <- volcano_plot_state()
  stopifnot(all(state$plot_df$status == "Other"), identical(state$plot_df$gene_label[state$label_rows], c("C", "A")))
  session$setInputs(volcano_p_col = "pvalue", volcano_max_labels = 0)
  stopifnot(nrow(volcano_plot_state()$plot_df) == 4, !length(volcano_plot_state()$label_rows))
  session$setInputs(volcano_label_mode = "manual", volcano_label_genes = "D")
  state <- volcano_plot_state()
  stopifnot(identical(state$plot_df$gene_label[state$label_rows], "D"), nzchar(output$deg_volcano_plot$src))
  stopifnot(is.null(state$y_limits))
  check_comparison_figure("volcano", c(8, 7))
  session$setInputs(volcano_auto_y = FALSE, volcano_y_min = 0.5, volcano_y_max = 2.5,
                    export_volcano_filename = "fixture_export", export_volcano_format = "png",
                    export_volcano_width = 7.6, export_volcano_height = 6.4, export_volcano_dpi = 100)
  zoomed <- volcano_plot_state()
  stopifnot(identical(zoomed$y_limits, c(0.5, 2.5)), identical(zoomed$plot_df, state$plot_df),
            identical(zoomed$label_rows, state$label_rows), nzchar(output$deg_volcano_plot$src))
  downloaded <- output$export_volcano_download
  stopifnot(identical(basename(downloaded), "fixture_export.png"))
  header <- file(downloaded, "rb")
  signature <- readBin(header, "raw", 8)
  seek(header, where = 16, origin = "start")
  dims <- readBin(header, integer(), 2, size = 4, endian = "big")
  seek(header, where = 8, origin = "start")
  dpi <- NULL
  repeat {
    chunk_size <- readBin(header, integer(), 1, size = 4, endian = "big")
    if (!length(chunk_size)) break
    chunk_type <- rawToChar(readBin(header, "raw", 4))
    if (identical(chunk_type, "pHYs")) {
      dots_per_meter <- readBin(header, integer(), 2, size = 4, endian = "big")
      if (identical(readBin(header, integer(), 1, size = 1), 1L)) dpi <- dots_per_meter * .0254
      break
    }
    seek(header, where = chunk_size + 4L, origin = "current")
  }
  close(header)
  stopifnot(identical(signature, as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))), identical(dims, c(760L, 640L)))
  if (capabilities("cairo") || requireNamespace("ragg", quietly = TRUE)) {
    stopifnot(length(dpi) == 2L, all(abs(dpi - 100) < .02))
  }
  session$setInputs(export_volcano_save = 1L)
  export_path <- file.path(data_dir, "figures", "fixture_export.png")
  stopifnot(file.exists(export_path), identical(readBin(export_path, "raw", 8), as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
  stopifnot(identical(unname(tools::md5sum(downloaded)), unname(tools::md5sum(export_path))))
  stopifnot(any(rna_result_files_state()$Tool == "Exported figures" & rna_result_files_state()$File == "fixture_export.png"))
  session$setInputs(export_volcano_save = 2L)
  stopifnot(identical(unname(tools::md5sum(downloaded)), unname(tools::md5sum(export_path))))
  session$setInputs(volcano_y_max = 0.5)
  error <- tryCatch({ volcano_plot_state(); NULL }, validation = identity)
  stopifnot(inherits(error, "validation"))
  session$setInputs(volcano_auto_y = TRUE)
  stopifnot(is.null(volcano_plot_state()$y_limits))
  session$setInputs(volcano_p_cutoff = -0.1)
  error <- tryCatch({ volcano_plot_state(); NULL }, validation = identity)
  stopifnot(inherits(error, "validation"), grepl("color p-value", conditionMessage(error), fixed = TRUE))
  session$setInputs(volcano_p_cutoff = 0.05, volcano_label_mode = "none")
  stopifnot(!length(volcano_plot_state()$label_rows))

  session$setInputs(plot_subtab = "PCA", pca_color_col = "treatment", pca_label_samples = TRUE)
  stopifnot(identical(pca_state()$mat, vst_fixture), identical(pca_state()$scale, "Variance-stabilized counts"),
            nzchar(output$pca_plot$src))
  session$setInputs(pca_source = unname(pca_files()[[1]]))
  stopifnot(identical(pca_state()$scale, "log2(normalized counts + 1)"))
  session$setInputs(pca_source = "__all__")
  session$setInputs(export_pca_format = "pdf", export_pca_filename = "fixture_PCA")
  stopifnot(identical(rawToChar(readBin(output$export_pca_download, "raw", 4)), "%PDF"))
  session$setInputs(export_pca_save = 1L)
  stopifnot(file.exists(file.path(data_dir, "figures", "fixture_PCA.pdf")))
  session$setInputs(plot_subtab = "Heatmap", heatmap_gene_mode = "manual", heatmap_genes = c("A", "B"),
                    export_heatmap_filename = "fixture_heatmap")
  check_comparison_figure("heatmap", app_env$heatmap_default_size(2))
  session$setInputs(export_heatmap_height = 8.75)
  stopifnot(output$deg_heatmap_plot$height == round(8.75 * app_env$comparison_preview_ppi))
  session$setInputs(export_heatmap_height = NA_real_)
  stopifnot(output$deg_heatmap_plot$height == round(app_env$heatmap_default_size(2)[2] * app_env$comparison_preview_ppi))
  stopifnot(nzchar(output$deg_heatmap_plot$src), basename(output$export_heatmap_download) == "fixture_heatmap.png")
  session$setInputs(export_heatmap_save = 1L)
  stopifnot(file.exists(file.path(data_dir, "figures", "fixture_heatmap.png")))
  # Measure the labels actually drawn on the device, including the clustered
  # row order and the final height available after annotations and sample IDs.
  drawn_rows <- function(height) {
    grDevices::pdf(NULL, width = 8.5, height = height)
    on.exit(grDevices::dev.off())
    draw_current_heatmap()
    chart <- grid::grid.get("layout")
    row_labels <- chart$grobs[[match("row_names", chart$layout$name)]]
    matrix <- chart$grobs[[match("matrix", chart$layout$name)]]
    heading <- chart$grobs[[match("main", chart$layout$name)]]
    list(font = row_labels$gp$fontsize, labels = row_labels$label,
         fill = matrix$children[[1]]$gp$fill, subtitle = heading$children[[2]]$label)
  }
  session$setInputs(heatmap_show_row_names = TRUE, heatmap_cluster_rows = TRUE,
                    heatmap_show_col_names = "show", heatmap_annotation_cols = "treatment",
                    heatmap_row_font_size = "auto", heatmap_col_font_size = "auto")
  small <- drawn_rows(app_env$heatmap_default_size(2)[2])
  session$setInputs(heatmap_genes = c(LETTERS[1:4], extra_genes, "AbsentGene"))
  dense <- drawn_rows(app_env$heatmap_default_size(100)[2])
  stopifnot(dense$font < small$font, length(dense$labels) == 100L,
            grepl("100 genes", dense$subtitle), !"AbsentGene" %in% dense$labels, length(dense$fill) == 200L)
  compact <- drawn_rows(4)
  stopifnot(compact$font <= dense$font, length(compact$labels) < 100L, length(compact$labels) > 1L,
            identical(compact$fill, dense$fill), all(compact$labels %in% dense$labels),
            grepl(sprintf("%d labeled", length(compact$labels)), compact$subtitle))
  session$setInputs(heatmap_row_font_size = "11")
  manual <- drawn_rows(4)
  stopifnot(manual$font == 11, identical(manual$labels, dense$labels), identical(manual$fill, dense$fill))
  session$setInputs(main_tabs = "GSEA", gsea_compare_col = "treatment", gsea_treatment = "Treated",
                    gsea_control = "Control", gsea_collection = "Hallmark", export_gsea_filename = "fixture_GSEA")
  stopifnot(nrow(chart_pathways()) == 2L, basename(output$export_gsea_download) == "fixture_GSEA.png")
  session$setInputs(export_gsea_save = 1L)
  stopifnot(file.exists(file.path(data_dir, "figures", "fixture_GSEA.png")))
  session$setInputs(main_tabs = "Differential Expression", deg_compare_col = "treatment",
                    deg_treatment = "Treated", deg_control = "Control")
})

private_figures <- file.path(root, "private_exports")
cat(sprintf("\nplot_export_dir <- %s\n", deparse(private_figures)), file = config_path, append = TRUE)
imported_app <- new.env(parent = globalenv())
sys.source(file.path(repo_root, "scripts_DoNotTouch", "Shiny", "app_server.R"), envir = imported_app)
shiny::testServer(imported_app$server, {
  session$setInputs(main_tabs = "Plots", plot_subtab = "PCA", export_pca_filename = "imported_PCA")
  session$setInputs(export_pca_save = 1L)
  stopifnot(file.exists(file.path(private_figures, "imported_PCA.png")),
            !file.exists(file.path(data_dir, "figures", "imported_PCA.png")))
})

notices <- character()
app_env$showNotification <- function(ui, ...) notices <<- c(notices, as.character(ui))
shiny::testServer(app_env$server, {
  # The host can rebuild the embedded server within one browser session.
  app_env$server(input, output, session)
  session$setInputs(main_tabs = "Plots", plot_subtab = "PCA", export_pca_filename = "refreshed_PCA")
  session$setInputs(export_pca_save = 1L)
  stopifnot(file.exists(file.path(data_dir, "figures", "refreshed_PCA.png")),
            sum(grepl("refreshed_PCA", notices, fixed = TRUE)) == 1L,
            !any(grepl("already saved", notices, fixed = TRUE)))
})

cat("Native completed RNA-seq comparison fixture passed.\n")
