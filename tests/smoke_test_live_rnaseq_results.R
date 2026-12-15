args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args)) args[[1L]] else ".")
root <- tempfile("csl-live-results-")
data_dir <- file.path(root, "data")
design <- file.path(data_dir, "manifest", "design_matrix.txt")
dir.create(dirname(design), recursive = TRUE)
writeLines(c("sample\ttreatment\tfilename", "S1\tControl\tS1", "S2\tTreated\tS2"), design)
config <- file.path(root, "config.R")
writeLines(c(sprintf("data_dir <- %s", deparse(data_dir)),
             sprintf("design_matrix_path <- %s", deparse(design)),
             sprintf("app_dir <- %s", deparse(file.path(repo, "scripts_DoNotTouch", "Shiny")))), config)
Sys.setenv(RNASEQ_SHINY_CONFIG = config)
viewer <- new.env(parent = globalenv())
sys.source(file.path(repo, "scripts_DoNotTouch", "Shiny", "app_server.R"), envir = viewer)

shiny::testServer(viewer$server, {
  session$setInputs(web_main_tabs = "Results Explorer", main_tabs = "QC")
  stopifnot(grepl("not been generated", output$star_status_ui$html))
  write_result <- function(path, lines) {
    path <- file.path(data_dir, path)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    writeLines(lines, path)
  }
  write_result("star/S2/S2Log.final.out", "Number of input reads |\t202")
  session$elapse(20001)
  stopifnot(is.null(output$star_status_ui), as.character(star_summary_table_df()$S2) == "202")

  norm <- "deseq2/normalized_counts_Treated_vs_Control(ref).txt"
  deg <- "deseq2/DEG_Treated_vs_Control(ref).txt"
  write_result(norm, c("\tDESCRIPTION\tS1\tS2", "GeneA\tNA\t1\t7"))
  session$elapse(20001)
  stopifnot(!NROW(completed_deseq_catalog()))
  deg_header <- "gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj"
  write_result(deg, c(deg_header, "GeneA\t10\t2.5\t0.001\t0.02"))
  session$elapse(20001)
  session$setInputs(main_tabs = "Differential Expression", deg_compare_col = "treatment",
                    deg_treatment = "Treated", deg_control = "Control")
  stopifnot(NROW(completed_deseq_catalog()) == 1L, deg_raw_df()$log2FoldChange == 2.5)
  write_result(deg, c(deg_header, "GeneA\t10\t12.75\t0.001\t0.02"))
  session$elapse(20001)
  stopifnot(deg_raw_df()$log2FoldChange == 12.75)

  collection <- "gseapy/Treated_vs_Control/Hallmark"
  report <- file.path(collection, "report.gseapy.Hallmark.csv")
  header <- "Term,NES,NOM p-val,FDR q-val"
  write_result(report, c(header, "First pathway,1.4,0.001,0.02", "Second pathway,1.9,0.002,0.03"))
  session$elapse(20001)
  session$setInputs(main_tabs = "GSEA", gsea_compare_col = "treatment", gsea_treatment = "Treated",
                    gsea_control = "Control", gsea_collection = "Hallmark", gsea_pathway = "Second pathway")
  stopifnot(NROW(gsea_report_df()) == 2L, is.null(output$gsea_summary_plots_ui))
  saved_plot <- file.path(collection, "DotPlot_Top10.Hallmark.png")
  write_result(saved_plot, "first plot fixture")
  session$elapse(20001)
  original <- output$gsea_summary_plots_ui$html
  stopifnot(grepl("DotPlot_Top10.Hallmark.png", original, fixed = TRUE))
  write_result(saved_plot, "replacement plot at the same path")
  session$elapse(20001)
  stopifnot(!identical(output$gsea_summary_plots_ui$html, original))
  write_result(report, c(header, "First pathway,1.4,0.001,0.02", "Second pathway,2.75,0.002,0.03"))
  session$elapse(20001)
  stopifnot(gsea_report_df()$NES[[2L]] == 2.75)

  # The optional gene-name DESeq2 run can finish independently of the gene-ID run.
  unlink(file.path(data_dir, c(norm, deg)))
  write_result(sub("^deseq2/", "deseq2_gene_name/", norm), c("\tDESCRIPTION\tS1\tS2", "GeneB\tNA\t8\t32"))
  write_result(sub("^deseq2/", "deseq2_gene_name/", deg), c(deg_header, "GeneB\t20\t2\t0.002\t0.01"))
  session$elapse(20001)
  session$setInputs(main_tabs = "Differential Expression", deg_label_mode = "gene_name")
  stopifnot(NROW(completed_deseq_catalog()) == 1L, identical(deg_raw_df()$gene_label, "GeneB"))
})
unlink(root, recursive = TRUE)
cat("An open RNA results session picked up STAR, differential expression, GSEA reports and delayed or replaced plots.\n")
