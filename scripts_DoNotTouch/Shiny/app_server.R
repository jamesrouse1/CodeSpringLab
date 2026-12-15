library(shiny)
DT_AVAILABLE <- requireNamespace("DT", quietly = TRUE)

app_dir <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
config_path <- Sys.getenv("RNASEQ_SHINY_CONFIG", unset = file.path(app_dir, "shiny_results_config.R"))
config_env <- new.env(parent = baseenv())

if (file.exists(config_path)) {
  sys.source(config_path, envir = config_env)
}

config_value <- function(name, default = NULL) {
  if (exists(name, envir = config_env, inherits = FALSE)) {
    get(name, envir = config_env, inherits = FALSE)
  } else {
    default
  }
}

app_dir <- normalizePath(
  path.expand(config_value("app_dir", app_dir)),
  winslash = "/",
  mustWork = FALSE
)
project_name <- config_value("project_name", Sys.getenv("RNASEQ_SHINY_PROJECT", unset = "example_dataset"))
results_root <- normalizePath(
  path.expand(config_value("results_root", Sys.getenv("RNASEQ_SHINY_RESULTS_ROOT", unset = "~/csl_results"))),
  winslash = "/",
  mustWork = FALSE
)
data_dir <- normalizePath(
  path.expand(config_value("data_dir", file.path(results_root, project_name, "data"))),
  winslash = "/",
  mustWork = FALSE
)
plot_export_dir <- config_value("plot_export_dir", "")
fastqc_dir <- file.path(data_dir, "fastqc")
fastqc_cutadapt_dir <- file.path(data_dir, "fastqc_cutadapt")
cutadapt_dir <- file.path(data_dir, "cutadapt")
qc_project_key <- digest::digest(data_dir, algo = "xxhash64")
design_matrix_path <- normalizePath(
  path.expand(config_value("design_matrix_path", file.path(data_dir, "design_matrix", "design_matrix.txt"))),
  winslash = "/",
  mustWork = FALSE
)
star_summary_path <- file.path(data_dir, "star_summary", "summary_matrix.txt")
counts_dir <- file.path(data_dir, "counts")
count_matrix_path <- file.path(counts_dir, "count_matrix.txt")
featurecounts_summary_path <- file.path(counts_dir, "featurecounts_summary.txt")
kallisto_dir <- file.path(data_dir, "kallisto")
rsem_dir <- file.path(data_dir, "rsem")
gtf_dir <- file.path(data_dir, "gtf")
pick_first_existing <- function(filename, dirs) {
  for (d in dirs) {
    p <- file.path(d, filename)
    if (file.exists(p)) return(p)
  }
  NULL
}
pick_first_existing_path <- function(paths) {
  paths <- unique(path.expand(paths[nzchar(paths)]))
  for (path in paths) {
    if (file.exists(path)) return(path)
  }
  NULL
}
configured_species <- tolower(trimws(as.character(config_value("genome_species", ""))[1]))
configured_genome_version <- tolower(trimws(as.character(config_value("genome_version", ""))[1]))
configured_gtf <- trimws(as.character(config_value("selected_gtf_path", ""))[1])
configured_gtf_for <- function(species) {
  if (!identical(configured_species, species) || !nzchar(configured_gtf)) return(NULL)
  pick_first_existing_path(configured_gtf)
}
mouse_gtf_path <- configured_gtf_for("mouse")
if (is.null(mouse_gtf_path)) {
  mouse_gtf_path <- pick_first_existing_path(c(
    file.path(gtf_dir, "gencode.vM39.primary_assembly.annotation.gtf"),
    "/grid/bsr/data/data/utama/genome/mouse_gencodeM39/gencode.vM39.primary_assembly.annotation.gtf",
    file.path(gtf_dir, "gencode.vM29.annotation.gtf"),
    "/grid/bsr/data/data/utama/genome/GRCm39_M29_gencode/gencode.vM29.annotation.gtf"
  ))
}
human_gtf_path <- configured_gtf_for("human")
if (is.null(human_gtf_path)) {
  human_gtf_path <- pick_first_existing_path(c(
    file.path(gtf_dir, "gencode.v50.primary_assembly.annotation.gtf"),
    "/grid/bsr/data/data/utama/genome/human_gencode50/gencode.v50.primary_assembly.annotation.gtf",
    file.path(gtf_dir, "gencode.v42.chr_patch_hapl_scaff.annotation.gtf"),
    "/grid/bsr/data/data/utama/genome/hg38_p13_gencode/gencode.v42.chr_patch_hapl_scaff.annotation.gtf"
  ))
}
maize_gtf_path <- configured_gtf_for("maize")
if (is.null(maize_gtf_path)) {
  maize_gtf_candidates <- switch(
    configured_genome_version,
    maize_nc350_nam1 = "/grid/bsr/data/data/utama/genome/maize/Zm-NC350-REFERENCE-NAM-1.0.gtf",
    maize_w22_nrgene2 = "/grid/bsr/data/data/utama/genome/maize/Zm-W22-REFERENCE-NRGENE-2.0.clean.gtf",
    "/grid/bsr/data/data/utama/genome/maize/Zm-B73-REFERENCE-NAM-5.0.gtf"
  )
  maize_gtf_path <- pick_first_existing_path(c(
    maize_gtf_candidates,
    file.path(gtf_dir, basename(maize_gtf_candidates))
  ))
}
optional_quantifiers_enabled <- !identical(configured_species, "maize")
deseq2_dir <- file.path(data_dir, "deseq2")
deseq2_gene_name_dir <- file.path(data_dir, "deseq2_gene_name")
gseapy_dir <- file.path(data_dir, "gseapy")
dir.create(deseq2_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(deseq2_gene_name_dir, recursive = TRUE, showWarnings = FALSE)
logo_search_dirs <- unique(c(
  path.expand(unlist(config_value("logo_search_dirs", character(0)))),
  path.expand("~/CodeSpringLab/scripts_DoNotTouch"),
  dirname(app_dir),
  app_dir
))

find_first_existing <- function(filename, dirs) {
  pick_first_existing(filename, dirs)
}

logo_csl_path <- find_first_existing("Logo_CSL.png", logo_search_dirs)
logo_path <- find_first_existing("Logo.png", logo_search_dirs)

safe_read_delim <- function(path, ...) {
  if (!file.exists(path)) return(NULL)
  args <- list(...)
  tryCatch({
    if (requireNamespace("data.table", quietly = TRUE) && is.null(args$row.names)) {
      args$file <- path
      args$data.table <- FALSE
      args$showProgress <- FALSE
      if (is.null(args$check.names)) args$check.names <- FALSE
      return(do.call(data.table::fread, args))
    }
    do.call(read.delim, c(list(file = path), args))
  }, error = function(e) NULL)
}

first_or_null <- function(x) {
  if (length(x)) x[1] else NULL
}

safe_tabular <- function(df, cols) {
  if (is.null(df)) return(as.data.frame(setNames(replicate(length(cols), logical(0), simplify = FALSE), cols)))
  df
}

status_box <- function(message, tone = c("info", "warning", "error")) {
  tone <- match.arg(tone)
  styles <- list(
    info = "margin-bottom: 12px; padding: 10px 12px; background: #eef5ff; border: 1px solid #b9d0f5; border-radius: 6px;",
    warning = "margin-bottom: 12px; padding: 10px 12px; background: #fff7e6; border: 1px solid #f0c36d; border-radius: 6px;",
    error = "margin-bottom: 12px; padding: 10px 12px; background: #fdeeee; border: 1px solid #efb0b0; border-radius: 6px;"
  )
  tags$div(style = styles[[tone]], message)
}

qc_sample_names <- function(stems) {
  sort(unique(sub("[._-]R[12]([._-]?[0-9]*)?$", "", stems, ignore.case = TRUE)))
}

available_qc_samples <- function(base_dir) {
  files <- list.files(base_dir, pattern = "_(fastqc|screen)\\.html$")
  qc_sample_names(sub("_(fastqc|screen)\\.html$", "", files))
}

read_star_qc <- function(star_dir, summary_path) {
  metrics <- c("Number of input reads", "Uniquely mapped reads %",
    "% of reads mapped to multiple loci", "% of reads mapped to too many loci",
    "% of reads unmapped: too short", "Mismatch rate per base, %", "Average input read length")
  out <- data.frame(metric = metrics, stringsAsFactors = FALSE)
  clean_metric <- function(x) trimws(sub("\\|$", "", trimws(as.character(x))))
  summary <- safe_read_delim(summary_path, check.names = FALSE, stringsAsFactors = FALSE, sep = "\t", header = TRUE)
  if (NCOL(summary) > 1L) {
    rows <- match(metrics, clean_metric(summary[[1L]]))
    for (sample in names(summary)[-1L]) out[[sample]] <- as.character(summary[[sample]][rows])
  }
  # The pipeline can write its aggregate before all samples finish. Overlay
  # available final logs in memory and retain samples found only in the aggregate.
  files <- if (dir.exists(star_dir)) list.files(star_dir, pattern = "Log\\.final\\.out$", recursive = TRUE, full.names = TRUE) else character()
  for (path in files) {
    sample <- if (dirname(path) == star_dir) sub("Log\\.final\\.out$", "", basename(path)) else basename(dirname(path))
    if (!nzchar(sample)) next
    lines <- tryCatch(readLines(path, warn = FALSE), error = function(e) character())
    fields <- strsplit(trimws(lines), "[[:space:]]*\\|[[:space:]]*|\t+")
    fields <- fields[lengths(fields) == 2L]
    rows <- match(metrics, trimws(vapply(fields, `[[`, character(1), 1L)))
    values <- trimws(vapply(fields, `[[`, character(1), 2L))[rows]
    available <- !is.na(values) & nzchar(values)
    if (!any(available)) next
    if (!sample %in% names(out)) out[[sample]] <- NA_character_
    out[[sample]][available] <- values[available]
  }
  values <- as.matrix(out[, -1L, drop = FALSE])
  out[rowSums(!is.na(values) & values != "") > 0L, , drop = FALSE]
}

read_featurecounts_table <- function(feature_dir, aggregate_path, qc = FALSE) {
  key <- if (qc) "Status" else "Geneid"
  empty <- setNames(data.frame(character(0)), key)
  out <- safe_read_delim(aggregate_path, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  malformed_qc <- qc && all(c("sample", "total_counts") %in% tolower(names(out)))
  if (!NROW(out) || ncol(out) < 2L || malformed_qc) out <- empty
  names(out)[1L] <- key
  out[[key]] <- trimws(as.character(out[[key]]))
  if (qc) out <- out[out[[key]] != "Status", , drop = FALSE]

  suffix <- if (qc) "_counts\\.txt\\.summary$" else "_counts\\.txt$"
  files <- list.files(feature_dir, suffix, recursive = TRUE, full.names = TRUE)
  samples <- ifelse(dirname(files) == feature_dir, sub(suffix, "", basename(files)), basename(dirname(files)))
  # Use the aggregate for samples it already contains. Read individual files
  # when a sample is missing or has been rerun since the aggregate was written.
  newer <- file.mtime(files) > file.mtime(aggregate_path)
  missing <- !samples %in% names(out)
  for (i in which(missing | (!is.na(newer) & newer))) {
    x <- tryCatch(utils::read.table(files[i], sep = "\t", header = TRUE, quote = "\"", comment.char = "#",
                                    check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!NROW(x) || ncol(x) < 2L) next
    labels <- trimws(as.character(x[[1L]]))
    vals <- suppressWarnings(as.numeric(x[[ncol(x)]]))
    if (any(!nzchar(labels)) || anyDuplicated(labels) || any(!is.finite(vals))) next
    # Shared annotation normally gives every sample the same genes. Append
    # new IDs if an imported count matrix contains a different feature set.
    extra <- setdiff(labels, out[[key]])
    if (length(extra)) {
      added <- out[rep(NA_integer_, length(extra)), , drop = FALSE]
      added[[key]] <- extra
      out <- rbind(out, added)
      rownames(out) <- NULL
    }
    out[[samples[i]]] <- vals[match(out[[key]], labels)]
  }
  for (col in setdiff(names(out), key)) out[[col]][is.na(out[[col]])] <- 0
  out
}

nonzero_count_rows <- function(x) {
  if (ncol(x) < 2L) return(x[FALSE, , drop = FALSE])
  x[rowSums(x[-1L] != 0, na.rm = TRUE) > 0L, , drop = FALSE]
}

read_featurecounts_qc <- function(feature_dir, aggregate_path, counts) {
  out <- read_featurecounts_table(feature_dir, aggregate_path, qc = TRUE)
  # Older native runs sometimes have counts without an assignment summary.
  # Only use this fallback for samples with a featureCounts input file.
  files <- list.files(feature_dir, "_counts\\.txt$", recursive = TRUE, full.names = TRUE)
  samples <- ifelse(dirname(files) == feature_dir, sub("_counts\\.txt$", "", basename(files)), basename(dirname(files)))
  missing <- setdiff(samples, names(out))
  if (length(missing)) {
    missing <- intersect(missing, names(counts))
    if (length(missing)) {
      if (!"Assigned" %in% out$Status) {
        out[nrow(out) + 1L, ] <- NA
        out$Status[nrow(out)] <- "Assigned"
      }
      for (sample in missing) {
        out[[sample]] <- 0
        out[[sample]][out$Status == "Assigned"] <- sum(counts[[sample]], na.rm = TRUE)
      }
    }
  }
  nonzero_count_rows(out)
}

design_df <- safe_read_delim(design_matrix_path, check.names = FALSE, stringsAsFactors = FALSE)
if (is.null(design_df)) {
  design_df <- data.frame(sample = character(0), filename = character(0), stringsAsFactors = FALSE)
}
if (ncol(design_df) > 0 && !("sample" %in% colnames(design_df))) {
  colnames(design_df)[1] <- "sample"
}
if (!("sample" %in% colnames(design_df))) {
  design_df$sample <- character(0)
}
design_df$sample <- trimws(as.character(design_df$sample))
if (!("filename" %in% colnames(design_df))) {
  design_df$filename <- design_df$sample
}
comparison_columns <- setdiff(colnames(design_df), c("sample", "filename"))
sample_sort_choices <- c("Alphabetical" = "__alpha__", setNames(comparison_columns, comparison_columns))

fastq_suffix <- "\\.f(ast)?q(\\.gz)?$"
qc_read_names <- function(sample, trimmed) {
  entry <- value_or(design_df$filename[match(sample, design_df$sample)], "")
  lanes <- lapply(strsplit(entry, ";", fixed = TRUE)[[1L]], function(lane) {
    basename(trimws(strsplit(lane, ",", fixed = TRUE)[[1L]]))
  })
  paired <- config_value("paired_end", any(lengths(lanes) > 1L))
  if (trimmed && length(lanes) > 1L) {
    return(list(R1 = paste0(sample, "_R1.fastq.gz"), R2 = if (isTRUE(paired)) paste0(sample, "_R2.fastq.gz")))
  }
  reads <- function(i) {
    files <- vapply(lanes[lengths(lanes) >= i], `[[`, character(1), i)
    files[grepl(fastq_suffix, files, ignore.case = TRUE)]
  }
  list(R1 = reads(1L), R2 = if (isTRUE(paired)) reads(2L))
}

featurecounts_dir <- file.path(data_dir, "featurecounts")

kallisto_abundance_files <- if (dir.exists(kallisto_dir)) list.files(kallisto_dir, pattern = "abundance.tsv", recursive = TRUE, full.names = TRUE) else character(0)
kallisto_sample_names <- sort(unique(basename(dirname(kallisto_abundance_files))))
rsem_saved_matrices <- if (dir.exists(counts_dir)) list.files(counts_dir, pattern = "^rsem_.*_matrix.*\\.txt$", full.names = TRUE) else character(0)
rsem_available <- optional_quantifiers_enabled && ((dir.exists(rsem_dir) && length(list.files(rsem_dir, pattern = "\\.(genes|isoforms)\\.results$", recursive = TRUE)) > 0) || length(rsem_saved_matrices) > 0)
deseq2_output_dirs <- c(deseq2_dir, deseq2_gene_name_dir)

human_bytes <- function(bytes) {
  bytes <- suppressWarnings(as.numeric(bytes))
  if (!length(bytes) || !is.finite(bytes) || bytes <= 0) return("0 B")
  units <- c("B", "KB", "MB", "GB", "TB")
  power <- min(floor(log(bytes, 1024)), length(units) - 1L)
  digits <- if (power == 0) 0 else 1
  paste0(format(round(bytes / (1024^power), digits), nsmall = digits, trim = TRUE), " ", units[[power + 1L]])
}

rna_tool_label <- function(folder, paths) {
  labels <- c(
    project = "Project-level",
    manifest = "Manifest",
    design_matrix = "Design matrix",
    fastqc = "FastQC",
    fastqc_cutadapt = "FastQC",
    cutadapt = "Cutadapt",
    star = "STAR",
    star_summary = "STAR",
    featurecounts = "featureCounts",
    counts = "Count matrices",
    deseq2 = "DESeq2",
    deseq2_gene_name = "DESeq2",
    figures = "Exported figures",
    gseapy = "GSEA",
    rsem = "RSEM",
    kallisto = "Kallisto",
    multiqc = "MultiQC",
    log = "Logs"
  )
  label <- unname(labels[folder])
  file <- basename(paths)
  label[folder %in% c("fastqc", "fastqc_cutadapt") & grepl("_screen\\.", file, ignore.case = TRUE)] <- "FastQ Screen"
  label[folder == "counts" & startsWith(file, "rsem_")] <- "RSEM"
  label[folder == "counts" & startsWith(file, "kallisto_")] <- "Kallisto"
  label[folder == "counts" & startsWith(file, "featurecounts_")] <- "featureCounts"
  label[folder %in% c("deseq2", "deseq2_gene_name", "gseapy") & endsWith(file, ".methods.tsv")] <- "Run metadata"
  ifelse(is.na(label) | !nzchar(label), gsub("_", " ", folder, fixed = TRUE), label)
}

rna_file_sample_label <- function(path, sample_ids = character(0)) {
  sample_ids <- unique(trimws(as.character(sample_ids)))
  sample_ids <- sample_ids[!is.na(sample_ids) & nzchar(sample_ids)]
  if (!length(sample_ids)) return("Project-level")
  parts <- strsplit(normalizePath(path, winslash = "/", mustWork = FALSE), "/", fixed = TRUE)[[1]]
  exact <- sample_ids[sample_ids %in% parts]
  if (length(exact)) return(exact[[which.max(nchar(exact))]])
  sample_keys <- gsub("[^a-z0-9]+", "", tolower(sample_ids))
  part_keys <- gsub("[^a-z0-9]+", "", tolower(parts))
  file_key <- gsub("[^a-z0-9]+", "", tolower(basename(path)))
  matched <- vapply(seq_along(sample_ids), function(i) {
    nzchar(sample_keys[[i]]) && (sample_keys[[i]] %in% part_keys || startsWith(file_key, sample_keys[[i]]))
  }, logical(1))
  if (!any(matched)) return("Project-level")
  candidates <- sample_ids[matched]
  candidates[[which.max(nchar(candidates))]]
}

rna_result_file_catalog <- function(root = data_dir, sample_ids = character(0)) {
  empty <- data.frame(Tool = character(0), Sample = character(0), File = character(0), Size = character(0), Modified = character(0), Bytes = numeric(0), `Absolute path` = character(0), `Copy path` = character(0), stringsAsFactors = FALSE, check.names = FALSE)
  if (!dir.exists(root)) return(empty)
  paths <- list.files(root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
  paths <- paths[file.exists(paths) & !dir.exists(paths)]
  if (!length(paths)) return(empty)
  info <- file.info(paths)
  absolute <- normalizePath(paths, winslash = "/", mustWork = FALSE)
  relative <- substring(absolute, nchar(normalizePath(root, winslash = "/", mustWork = FALSE)) + 2L)
  tool_folder <- sub("/.*$", "", relative)
  tool_folder[!grepl("/", relative, fixed = TRUE)] <- "project"
  data.frame(
    Tool = rna_tool_label(tool_folder, absolute),
    Sample = vapply(absolute, rna_file_sample_label, character(1), sample_ids = sample_ids),
    File = basename(absolute),
    Size = vapply(info$size, human_bytes, character(1)),
    Modified = format(info$mtime, "%Y-%m-%d %H:%M"),
    Bytes = info$size,
    `Absolute path` = absolute,
    `Copy path` = vapply(absolute, function(path) {
      sprintf(
        "<button type=\"button\" class=\"btn btn-default btn-xs copy-result-path\" data-path=\"%s\">Copy path</button>",
        htmltools::htmlEscape(path, attribute = TRUE)
      )
    }, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

design_samples <- unique(as.character(design_df$sample))
design_samples <- design_samples[!is.na(design_samples) & nzchar(design_samples)]
samples <- if (length(design_samples)) design_samples else {
  header <- safe_read_delim(count_matrix_path, nrows = 0L, check.names = FALSE, stringsAsFactors = FALSE)
  feature_files <- list.files(featurecounts_dir, "_counts\\.txt$", recursive = TRUE, full.names = TRUE)
  feature_samples <- ifelse(dirname(feature_files) == featurecounts_dir,
                            sub("_counts\\.txt$", "", basename(feature_files)), basename(dirname(feature_files)))
  fallback <- unique(c(setdiff(names(read_star_qc(file.path(data_dir, "star"), star_summary_path)), "metric"),
                       names(header)[-1L], feature_samples, available_qc_samples(fastqc_dir),
                       available_qc_samples(fastqc_cutadapt_dir), kallisto_sample_names,
                       if (rsem_available) list.files(rsem_dir) else character()))
  sort(fallback[!is.na(fallback) & nzchar(fallback) & !grepl("\\.(txt|tsv|csv|html|png|pdf)$", fallback, ignore.case = TRUE)])
}
rna_result_files <- rna_result_file_catalog(sample_ids = samples)
result_resource_prefix <- function(folder) {
  prefix <- paste0("rna-", digest::digest(folder, algo = "xxhash64"))
  if (dir.exists(folder) && !prefix %in% names(resourcePaths())) addResourcePath(prefix, folder)
  prefix
}

result_file_url <- function(folder, relative) {
  encoded <- vapply(strsplit(enc2utf8(relative), "/", fixed = TRUE), function(parts) {
    paste(vapply(parts, utils::URLencode, character(1), reserved = TRUE, repeated = TRUE), collapse = "/")
  }, character(1))
  info <- file.info(file.path(folder, relative), extra_cols = FALSE)
  paste0(result_resource_prefix(folder), "/", encoded,
         "?v=", sprintf("%.6f", as.numeric(info$mtime)), "-", info$size)
}

rna_result_stamps <- function() {
  metadata <- function(paths) {
    paths <- sort(unique(as.character(paths)))
    info <- file.info(paths, extra_cols = FALSE)
    keep <- !is.na(info$size) & !info$isdir
    data.frame(path = paths[keep], size = info$size[keep], modified = as.numeric(info$mtime[keep]))
  }
  gsea <- list.files(gseapy_dir, pattern = "\\.(csv|png|jpg|jpeg|svg|pdf)$", recursive = TRUE, full.names = TRUE)
  reports <- grepl("^report\\.gseapy\\..*\\.csv$", basename(gsea))
  trimmed <- metadata(list.files(cutadapt_dir, fastq_suffix, full.names = TRUE, ignore.case = TRUE))
  list(
    star = metadata(c(star_summary_path, list.files(file.path(data_dir, "star"), "Log\\.final\\.out$", recursive = TRUE, full.names = TRUE))),
    counts = metadata(c(count_matrix_path, featurecounts_summary_path,
                        list.files(file.path(data_dir, "featurecounts"), "_counts\\.txt(\\.summary)?$", recursive = TRUE, full.names = TRUE))),
    deseq = metadata(list.files(deseq2_output_dirs, "^(DEG_|normalized_counts_|pca_).+\\.(txt|png|rds)$", full.names = TRUE)),
    gsea = metadata(gsea[reports]),
    gsea_plots = metadata(gsea[!reports & !grepl("\\.(csv|rendered\\.png)$", gsea)]),
    rsem = metadata(if (optional_quantifiers_enabled) c(
      list.files(rsem_dir, "\\.(genes|isoforms)\\.results$", recursive = TRUE, full.names = TRUE),
      list.files(counts_dir, "^rsem_.*\\.txt$", full.names = TRUE))),
    kallisto = metadata(if (optional_quantifiers_enabled) c(
      list.files(kallisto_dir, "^abundance\\.tsv$", recursive = TRUE, full.names = TRUE),
      list.files(kallisto_dir, "^kallisto_transcript_matrix.*\\.(tsv|txt)$", full.names = TRUE),
      list.files(counts_dir, "^kallisto_.*\\.txt$", full.names = TRUE))),
    cutadapt = trimmed$path[trimmed$size > 0],
    fastqc = metadata(list.files(c(fastqc_dir, fastqc_cutadapt_dir), "_(fastqc|screen)\\.html$", full.names = TRUE))
  )
}
if (!is.null(logo_csl_path)) addResourcePath("logo_csl_asset", dirname(logo_csl_path))
if (!is.null(logo_path)) addResourcePath("logo_asset", dirname(logo_path))

normalize_sample_token <- function(x) {
  x <- tolower(trimws(as.character(value_or(x, ""))))
  gsub("[^a-z0-9]+", "", x)
}

qc_read_stems <- function(sample, read, filenames) {
  unique(c(sub(fastq_suffix, "", filenames[[read]], ignore.case = TRUE),
           paste(sample, read, "001", sep = "_"), paste(sample, read, sep = "_"),
           if (read == "R1") sample))
}

cutadapt_reads_available <- function(sample, files) {
  reads <- qc_read_names(sample, trimmed = TRUE)
  if (length(reads$R1)) {
    if (isTRUE(config_value("paired_end", FALSE)) && !length(reads$R2)) return(FALSE)
    return(all(unlist(reads, use.names = FALSE) %in% basename(files)))
  }
  # An imported design may contain only a sample ID.
  stems <- sub(fastq_suffix, "", basename(files), ignore.case = TRUE)
  has_mate <- function(read) {
    suffix <- paste0("[._-]", read, "([._-]?[0-9]*)?$")
    matches <- stems[grepl(suffix, stems, ignore.case = TRUE)]
    any(sub(suffix, "", matches, ignore.case = TRUE) == sample) ||
      (read == "R1" && sample %in% stems)
  }
  has_mate("R1") && (!isTRUE(config_value("paired_end", FALSE)) || has_mate("R2"))
}

qc_file_map <- function(sample, read, trimmed, files) {
  base_dir <- if (trimmed) fastqc_cutadapt_dir else fastqc_dir
  files <- files[dirname(files) == base_dir]
  stems <- qc_read_stems(sample, read, qc_read_names(sample, trimmed))
  find_report <- function(suffix) {
    ending <- paste0("_", suffix, ".html")
    paths <- files[endsWith(basename(files), ending)]
    filenames <- basename(paths)
    exact <- match(paste0(stems, ending), filenames, nomatch = 0L)
    if (any(exact > 0L)) return(paths[exact[exact > 0L][1L]])
    # Older reports also used punctuation variants of the sample and mate names.
    regex <- paste0("[._-]", read, "([._-]?[0-9]*)?", "_", suffix, "\\.html$")
    candidates <- paths[grepl(regex, filenames, ignore.case = TRUE)]
    keys <- normalize_sample_token(sub(regex, "", basename(candidates), ignore.case = TRUE))
    hit <- candidates[keys == normalize_sample_token(sample)]
    if (length(hit) == 1L) hit else NULL
  }
  list(fastqc = find_report("fastqc"), screen = find_report("screen"))
}

iframe_or_message <- function(path, height = "calc(100vh - 210px)", missing_message = NULL) {
  if (!length(path) || !file.exists(path)) {
    return(tags$p(value_or(missing_message, "Report file is unavailable.")))
  }
  rel <- basename(path)
  height_css <- if (is.numeric(height)) paste0(height, "px") else height
  tags$iframe(
    class = "qc-report-frame",
    src = result_file_url(dirname(path), rel),
    onload = "window.cslBindFastqcLinks && window.cslBindFastqcLinks(this);",
    style = sprintf("width: 100%%; height: %s; min-height: 680px; border: 1px solid #d7e0ea;", height_css)
  )
}

kallisto_abundance_path <- function(sample_name) {
  direct <- file.path(kallisto_dir, sample_name, "abundance.tsv")
  if (file.exists(direct)) return(direct)
  sample_key <- normalize_sample_token(sample_name)
  idx <- match(sample_key, normalize_sample_token(kallisto_sample_names), nomatch = 0)
  if (idx > 0) {
    candidate <- file.path(kallisto_dir, kallisto_sample_names[idx], "abundance.tsv")
    if (file.exists(candidate)) return(candidate)
  }
  direct
}

read_kallisto_abundance <- function(sample_name) {
  file_path <- kallisto_abundance_path(sample_name)
  if (!file.exists(file_path)) {
    return(NULL)
  }
  df <- read.delim(file_path, check.names = FALSE, stringsAsFactors = FALSE)
  parts <- strsplit(df$target_id, "\\|", fixed = FALSE)
  df$transcript_id <- vapply(parts, function(x) if (length(x) >= 1) x[1] else NA_character_, character(1))
  df$gene_id <- vapply(parts, function(x) if (length(x) >= 2) x[2] else NA_character_, character(1))
  df$transcript_name <- vapply(parts, function(x) if (length(x) >= 5) x[5] else NA_character_, character(1))
  df$gene_symbol <- vapply(parts, function(x) if (length(x) >= 6) x[6] else NA_character_, character(1))
  df$biotype <- vapply(parts, function(x) if (length(x) >= 8) x[8] else NA_character_, character(1))
  df <- df[order(-df$tpm, -df$est_counts, df$gene_symbol, df$transcript_name), , drop = FALSE]
  df[, c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype", "tpm", "est_counts", "length", "eff_length")]
}

kallisto_matrix_path <- file.path(kallisto_dir, "kallisto_transcript_matrix.tsv")

read_kallisto_matrix <- function() {
  if (!file.exists(kallisto_matrix_path)) return(NULL)
  safe_read_delim(kallisto_matrix_path, check.names = FALSE, stringsAsFactors = FALSE)
}

write_kallisto_matrix <- function(df) {
  if (is.null(df)) return(invisible(FALSE))
  write.table(df, kallisto_matrix_path, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(TRUE)
}

build_kallisto_matrix <- function(sample_names) {
  per_sample <- lapply(sample_names, function(s) {
    df <- read_kallisto_abundance(s)
    if (is.null(df)) return(NULL)
    keep <- df[, c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype", "tpm"), drop = FALSE]
    colnames(keep)[colnames(keep) == "tpm"] <- s
    keep
  })
  per_sample <- per_sample[!vapply(per_sample, is.null, logical(1))]
  if (!length(per_sample)) return(NULL)
  merged <- Reduce(
    function(x, y) merge(
      x, y,
      by = c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype"),
      all = TRUE
    ),
    per_sample
  )
  sample_cols <- setdiff(colnames(merged), c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype"))
  merged[sample_cols][is.na(merged[sample_cols])] <- 0
  merged
}

read_rsem_result <- function(sample_name, data_type = c("genes", "isoforms")) {
  data_type <- match.arg(data_type)
  suffix <- if (identical(data_type, "genes")) "genes.results" else "isoforms.results"
  file_path <- file.path(rsem_dir, sample_name, paste0(sample_name, ".", suffix))
  if (!file.exists(file_path)) {
    return(NULL)
  }
  read.delim(file_path, check.names = FALSE, stringsAsFactors = FALSE)
}

build_rsem_matrix <- function(sample_names, data_type = c("genes", "isoforms"), metric = "expected_count") {
  data_type <- match.arg(data_type)
  key_cols <- if (identical(data_type, "genes")) c("gene_id") else c("transcript_id", "gene_id")
  per_sample <- lapply(sample_names, function(s) {
    df <- read_rsem_result(s, data_type)
    if (is.null(df) || !(metric %in% colnames(df))) return(NULL)
    keep <- df[, c(key_cols, metric), drop = FALSE]
    colnames(keep)[colnames(keep) == metric] <- s
    keep
  })
  per_sample <- per_sample[!vapply(per_sample, is.null, logical(1))]
  if (!length(per_sample)) return(NULL)
  merged <- Reduce(
    function(x, y) merge(x, y, by = key_cols, all = TRUE),
    per_sample
  )
  sample_cols <- setdiff(colnames(merged), key_cols)
  merged[sample_cols][is.na(merged[sample_cols])] <- 0
  id_col <- if (identical(data_type, "genes")) "gene_id" else "transcript_id"
  merged[order(merged[[id_col]]), , drop = FALSE]
}

rsem_metric_token <- function(metric) {
  switch(
    as.character(metric),
    "TPM" = "tpm",
    "FPKM" = "fpkm",
    "expected_count" = "expected_count",
    tolower(as.character(metric))
  )
}

rsem_saved_matrix_path <- function(data_type = "genes", metric = "TPM", label_mode = "gene_id") {
  token <- rsem_metric_token(metric)
  stem <- if (identical(data_type, "isoforms")) {
    paste0("rsem_isoform_", token, "_matrix")
  } else {
    paste0("rsem_", token, "_matrix")
  }
  converted <- file.path(counts_dir, paste0(stem, "_gene_name.txt"))
  base <- file.path(counts_dir, paste0(stem, ".txt"))
  if (identical(label_mode, "gene_name") && file.exists(converted)) return(converted)
  if (file.exists(base)) return(base)
  if (identical(label_mode, "gene_name") && file.exists(converted)) return(converted)
  base
}

kallisto_metric_token <- function(metric) {
  switch(
    as.character(metric),
    "tpm" = "tpm",
    "est_counts" = "est_counts",
    "TPM" = "tpm",
    "Estimated counts" = "est_counts",
    tolower(as.character(metric))
  )
}

kallisto_saved_matrix_path <- function(metric = "tpm", label_mode = "target_id") {
  token <- kallisto_metric_token(metric)
  stem <- paste0("kallisto_", token, "_matrix")
  converted <- file.path(counts_dir, paste0(stem, "_gene_name.txt"))
  base <- file.path(counts_dir, paste0(stem, ".txt"))
  if (identical(label_mode, "gene_name") && file.exists(converted)) return(converted)
  if (file.exists(base)) return(base)
  legacy <- file.path(kallisto_dir, "kallisto_transcript_matrix.tsv")
  if (identical(token, "tpm") && file.exists(legacy)) return(legacy)
  base
}

read_saved_count_matrix <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  safe_read_delim(path, check.names = FALSE, stringsAsFactors = FALSE)
}

gene_name_matrix_path <- function(path) {
  sub("(\\.txt|\\.tsv)$", "_gene_name.txt", path)
}

looks_like_transcript_id <- function(ids) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) return(FALSE)
  ids <- head(ids, 500)
  mean(grepl("^(ENST|ENSMUST|ENS[A-Z]*T)[0-9]+", ids)) >= 0.5
}

parse_kallisto_target_metadata <- function(target_id) {
  target_id <- as.character(target_id)
  parts <- strsplit(target_id, "\\|", fixed = FALSE)
  data.frame(
    target_id = target_id,
    transcript_id = vapply(parts, function(x) if (length(x) >= 1) x[1] else NA_character_, character(1)),
    gene_id = vapply(parts, function(x) if (length(x) >= 2) x[2] else NA_character_, character(1)),
    transcript_name = vapply(parts, function(x) if (length(x) >= 5) x[5] else NA_character_, character(1)),
    gene_name = vapply(parts, function(x) if (length(x) >= 6) x[6] else NA_character_, character(1)),
    biotype = vapply(parts, function(x) if (length(x) >= 8) x[8] else NA_character_, character(1)),
    stringsAsFactors = FALSE
  )
}

collect_kallisto_filter_values <- function(sample_names, column_name) {
  vals <- unlist(lapply(sample_names, function(s) {
    df <- read_kallisto_abundance(s)
    if (is.null(df) || !(column_name %in% colnames(df))) return(character(0))
    as.character(df[[column_name]])
  }), use.names = FALSE)
  vals <- sort(unique(vals))
  vals[!is.na(vals) & nzchar(vals)]
}

strip_version <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

detect_species_from_ids <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(NA_character_)
  x_head <- head(x, 500)
  if (sum(grepl("^Zm[0-9]+[A-Za-z]*[0-9]+", x_head)) > 0) return("maize")
  if (sum(grepl("^ENSMUSG", x_head) | grepl("^ENSMUST", x_head)) > 0) return("mouse")
  if (sum(grepl("^ENSG", x_head) | grepl("^ENST", x_head)) > 0) return("human")
  if (sum(grepl("^Gm[0-9]+$", x_head) | grepl("^[A-Z][a-z0-9]+$", x_head) | grepl("Rik$", x_head)) > sum(grepl("^[A-Z0-9\\-]+$", x_head))) return("mouse")
  if (sum(grepl("^[A-Z0-9\\-]+$", x_head)) > 0) return("human")
  NA_character_
}

read_gtf_gene_map <- function(gtf_path) {
  if (is.null(gtf_path) || !length(gtf_path) || !nzchar(gtf_path[[1]]) || !file.exists(gtf_path[[1]])) return(NULL)
  gtf_path <- gtf_path[[1]]
  lines <- readLines(gtf_path, warn = FALSE)
  lines <- lines[substr(lines, 1, 1) != "#"]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  fields <- fields[vapply(fields, length, integer(1)) >= 9]
  gene_fields <- fields[vapply(fields, function(x) identical(x[3], "gene"), logical(1))]
  if (!length(gene_fields)) return(NULL)
  attrs <- vapply(gene_fields, function(x) x[9], character(1))
  gene_id <- sub('.*gene_id "([^"]+)".*', "\\1", attrs)
  gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", attrs)
  keep <- gene_id != attrs & gene_name != attrs & nzchar(gene_id) & nzchar(gene_name)
  map <- data.frame(
    gene_id = gene_id[keep],
    gene_id_stripped = strip_version(gene_id[keep]),
    gene_name = gene_name[keep],
    stringsAsFactors = FALSE
  )
  map <- map[!duplicated(map$gene_id), , drop = FALSE]
  map
}

looks_like_gene_id <- function(ids) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) return(FALSE)
  ids <- head(ids, 500)
  mean(grepl("^(ENSG|ENSMUSG|ENS[A-Z]*G)[0-9]+|^Zm[0-9]+[A-Za-z]*[0-9]+", ids)) >= 0.5
}

convert_gene_labels <- function(ids, map_df) {
  ids <- as.character(ids)
  current_species <- detect_species_from_ids(ids)
  current_type <- if (looks_like_gene_id(ids)) "gene_id" else "gene_name"
  target_type <- if (identical(current_type, "gene_id")) "gene_name" else "gene_id"
  if (is.null(map_df) || !length(ids)) {
    return(list(values = ids, from = current_type, to = target_type, species = current_species, changed = FALSE, mapped = 0))
  }
  if (identical(current_type, "gene_id")) {
    idx <- match(strip_version(ids), map_df$gene_id_stripped)
    converted <- map_df$gene_name[idx]
    mapped <- sum(!is.na(converted) & nzchar(converted))
    converted[is.na(converted) | !nzchar(converted)] <- ids[is.na(converted) | !nzchar(converted)]
    return(list(values = converted, from = "gene_id", to = "gene_name", species = current_species, changed = mapped > 0, mapped = mapped))
  }
  name_map <- map_df[!duplicated(map_df$gene_name), c("gene_name", "gene_id"), drop = FALSE]
  idx <- match(ids, name_map$gene_name)
  converted <- name_map$gene_id[idx]
  mapped <- sum(!is.na(converted) & nzchar(converted))
  converted[is.na(converted) | !nzchar(converted)] <- ids[is.na(converted) | !nzchar(converted)]
  list(values = converted, from = "gene_name", to = "gene_id", species = current_species, changed = mapped > 0, mapped = mapped)
}

value_or <- function(x, default) {
  if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) default else x
}

pvalue_columns <- function(df) {
  if (is.null(df) || !NCOL(df)) return(character(0))
  names(df)[grepl("(^p$|pvalue|p\\.value|p_value|p-val|p\\.val|padj|adj\\.p|fdr|qvalue|q\\.value|q_value|q-val)", names(df), ignore.case = TRUE)]
}

pvalue_render_js <- function(digits = 3) {
  DT::JS(sprintf(
    "function(data, type, row, meta) {
       if (type === 'display' || type === 'filter') {
         var x = parseFloat(data);
         if (!isNaN(x) && isFinite(x)) return x.toExponential(%d);
       }
       return data;
     }",
    digits
  ))
}

table_widget <- function(id) {
  tags$div(
    class = "table-scroll-shell",
    if (DT_AVAILABLE) {
      DT::DTOutput(id)
    } else {
      tableOutput(id)
    }
  )
}

simple_dt <- function(df, page_length = 50, scroll_y = "520px", dom = "lfrtip", container = NULL) {
  pvalue_cols_all <- pvalue_columns(df)
  pvalue_targets <- match(pvalue_cols_all, names(df), nomatch = 0) - 1
  pvalue_targets <- pvalue_targets[pvalue_targets >= 0]
  column_defs <- c(
    list(list(width = "118px", targets = "_all")),
    lapply(pvalue_targets, function(target) list(targets = target, render = pvalue_render_js(3)))
  )
  dt_args <- list(
    data = df,
    rownames = FALSE,
    class = "compact stripe hover cell-border",
    options = list(
      scrollX = TRUE,
      scrollY = scroll_y,
      pageLength = page_length,
      lengthMenu = list(c(25, 50, 100, -1), c("25", "50", "100", "All")),
      paging = TRUE,
      pagingType = "full_numbers",
      dom = dom,
      deferRender = TRUE,
      processing = FALSE,
      searchDelay = 350,
      autoWidth = FALSE,
      columnDefs = column_defs
    )
  )
  if (!is.null(container)) dt_args$container <- container
  dt <- do.call(DT::datatable, dt_args)
  numeric_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  if (length(numeric_cols)) {
    pvalue_cols <- intersect(numeric_cols, pvalue_cols_all)
    integer_cols <- numeric_cols[vapply(df[numeric_cols], function(x) {
      finite <- x[is.finite(x) & !is.na(x)]
      length(finite) == 0 || all(abs(finite - round(finite)) < 1e-8)
    }, logical(1))]
    decimal_cols <- setdiff(numeric_cols, c(integer_cols, pvalue_cols))
    if (length(integer_cols)) dt <- DT::formatRound(dt, columns = integer_cols, digits = 0)
    if (length(decimal_cols)) dt <- DT::formatRound(dt, columns = decimal_cols, digits = 2)
  }
  dt
}

sample_annotation_col <- function(preferred = NULL) {
  preferred <- value_or(preferred, "")
  if (nzchar(preferred) && preferred %in% comparison_columns) return(preferred)
  if ("treatment" %in% comparison_columns) return("treatment")
  first_or_null(comparison_columns)
}

matrix_id_cols <- function(df) {
  sample_cols <- intersect(samples, colnames(df))
  setdiff(colnames(df), sample_cols)
}

format_numeric_commas <- function(df) {
  if (is.null(df) || !nrow(df)) return(df)
  out <- df
  p_cols <- pvalue_columns(out)
  for (nm in colnames(out)) {
    if (is.numeric(out[[nm]])) {
      if (nm %in% p_cols) {
        out[[nm]] <- ifelse(is.na(out[[nm]]), NA_character_, sprintf("%.3e", out[[nm]]))
      } else {
        out[[nm]] <- ifelse(
          is.na(out[[nm]]),
          NA_character_,
          prettyNum(out[[nm]], big.mark = ",", scientific = FALSE, trim = TRUE)
        )
      }
    }
  }
  out
}

sort_df_by_col <- function(df, sort_col, sort_dir = "asc") {
  if (is.null(df) || !nrow(df) || is.null(sort_col) || !nzchar(sort_col) || !(sort_col %in% colnames(df))) {
    return(df)
  }
  vals <- df[[sort_col]]
  suppress_num <- suppressWarnings(as.numeric(gsub(",", "", as.character(vals), fixed = TRUE)))
  ord <- if (sum(!is.na(suppress_num)) > 0) {
    if (identical(sort_dir, "desc")) order(-suppress_num, na.last = TRUE) else order(suppress_num, na.last = TRUE)
  } else {
    if (identical(sort_dir, "desc")) order(as.character(vals), decreasing = TRUE, na.last = TRUE) else order(as.character(vals), na.last = TRUE)
  }
  df[ord, , drop = FALSE]
}

order_sample_columns <- function(df, annotation_col = "__alpha__", design_df = NULL, id_cols = character(0)) {
  if (is.null(df) || !nrow(df)) return(df)
  id_cols <- intersect(id_cols, colnames(df))
  sample_cols <- setdiff(colnames(df), id_cols)
  if (!length(sample_cols)) return(df)
  if (!is.null(design_df) && !is.null(annotation_col) && nzchar(annotation_col) && !identical(annotation_col, "__alpha__") && annotation_col %in% colnames(design_df)) {
    ann_vals <- as.character(design_df[[annotation_col]][match(sample_cols, design_df$sample)])
    ann_vals[is.na(ann_vals) | !nzchar(ann_vals)] <- "~"
    ord <- order(ann_vals, sample_cols)
  } else {
    ord <- order(sample_cols)
  }
  df[, c(id_cols, sample_cols[ord]), drop = FALSE]
}

build_group_header_container <- function(df, id_cols = character(0), annotation_col = NULL, design_df = NULL) {
  if (!DT_AVAILABLE || is.null(annotation_col) || !nzchar(annotation_col) || is.null(design_df) || !(annotation_col %in% colnames(design_df))) {
    return(NULL)
  }
  cols <- colnames(df)
  sample_cols <- setdiff(cols, id_cols)
  ann_vals <- as.character(design_df[[annotation_col]][match(sample_cols, design_df$sample)])
  ann_vals[is.na(ann_vals) | !nzchar(ann_vals)] <- "Unassigned"
  run_ids <- cumsum(c(TRUE, ann_vals[-1] != ann_vals[-length(ann_vals)]))
  blocks <- split(seq_along(sample_cols), run_ids)
  palette <- c("#0f62c6", "#15936f", "#2a7fbe", "#1f9d8a", "#3c78b4", "#2b8f7d", "#4c6fb0", "#2f7f75")
  top_cells <- list()
  if (length(id_cols)) {
    top_cells[[length(top_cells) + 1]] <- tags$th(colspan = length(id_cols), "")
  }
  for (i in seq_along(blocks)) {
    idx <- blocks[[i]]
    grp <- ann_vals[idx[1]]
    bg <- palette[((i - 1) %% length(palette)) + 1]
    top_cells[[length(top_cells) + 1]] <- tags$th(
      colspan = length(idx),
      style = paste0("text-align:center;color:#fff;background:", bg, ";font-size:11px;white-space:nowrap;"),
      grp
    )
  }
  bottom_cells <- lapply(cols, function(x) tags$th(x))
  tags$table(
    class = "display compact cell-border stripe hover",
    tags$thead(
      tags$tr(top_cells),
      tags$tr(bottom_cells)
    )
  )
}

aggregate_display_matrix <- function(df, label_col, keep_cols = character(0)) {
  sample_cols <- setdiff(colnames(df), c(label_col, keep_cols))
  if (!length(sample_cols)) return(df)
  agg <- aggregate(df[, sample_cols, drop = FALSE], by = list(df[[label_col]]), FUN = sum, na.rm = TRUE)
  colnames(agg)[1] <- label_col
  if (length(keep_cols)) {
    meta <- df[, c(label_col, keep_cols), drop = FALSE]
    meta <- meta[!duplicated(meta[[label_col]]), , drop = FALSE]
    agg <- merge(meta, agg, by = label_col, all.y = TRUE, sort = FALSE)
  }
  agg[order(agg[[label_col]]), , drop = FALSE]
}

sanitize_filename <- function(x) {
  x <- trimws(value_or(x, ""))
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}


download_filename <- function(prefix, ext = "csv") {
  clean_project <- sanitize_filename(project_name)
  clean_prefix <- sanitize_filename(prefix)
  if (!nzchar(clean_project)) clean_project <- "rna_seq_project"
  if (!nzchar(clean_prefix)) clean_prefix <- "table"
  paste0(clean_project, "_", clean_prefix, "_", format(Sys.Date(), "%Y%m%d"), ".", ext)
}

volcano_figure_size <- c(8, 7)
comparison_preview_ppi <- 132

comparison_figure_inches <- function(width, height, defaults) {
  inches <- c(value_or(width, defaults[[1L]]), value_or(height, defaults[[2L]]))
  validate(need(length(inches) == 2L && all(is.finite(inches) & inches >= 2 & inches <= 24),
                "Choose a width and height from 2 to 24 inches."))
  inches
}

plot_export_controls <- function(id, size = NULL) {
  prefix <- paste0("export_", id, "_")
  div(class = "plot-export",
      div(class = "plot-export-actions",
          downloadButton(paste0(prefix, "download"), "Download"),
          actionButton(paste0(prefix, "save"), "Save to server", icon = icon("save"))),
      tags$details(
        tags$summary("Export settings"),
        div(class = "plot-export-settings",
            selectInput(paste0(prefix, "format"), "Format", c("PNG" = "png", "PDF (vector)" = "pdf"), selectize = FALSE),
            conditionalPanel(sprintf("input.%sformat !== 'pdf'", prefix),
                numericInput(paste0(prefix, "dpi"), "PNG resolution (DPI)", value = 300, min = 72, max = 600, step = 1)),
            if (!is.null(size)) numericInput(paste0(prefix, "width"), "Width (in)", value = size[[1]], min = 2, max = 24, step = .25),
            if (!is.null(size)) {
              if (id == "heatmap") {
                numericInput(paste0(prefix, "height"), "Height (in, blank for auto)", value = "", min = 2, max = 24, step = .25)
              } else {
                numericInput(paste0(prefix, "height"), "Height (in)", value = size[[2]], min = 2, max = 24, step = .25)
              }
            },
            textInput(paste0(prefix, "filename"), "Filename (optional)", placeholder = "Use plot name")
        )
      ))
}

safe_download_df <- function(expr, empty_message = "No data available.") {
  tryCatch({
    df <- force(expr)
    if (is.null(df)) {
      data.frame(message = empty_message, stringsAsFactors = FALSE)
    } else {
      as.data.frame(df, stringsAsFactors = FALSE)
    }
  }, error = function(e) {
    data.frame(message = empty_message, stringsAsFactors = FALSE)
  })
}

write_csv_download <- function(df, file) {
  if (is.null(df)) df <- data.frame()
  write.csv(as.data.frame(df, stringsAsFactors = FALSE), file, row.names = FALSE, na = "")
}

download_table_button <- function(id, label) {
  tags$div(
    style = "margin-top: 8px; margin-bottom: 12px;",
    downloadButton(id, label, class = "btn-sm")
  )
}

gseapy_comparison_dir <- function(treatment_value, control_value) {
  if (!dir.exists(gseapy_dir)) return(NULL)
  has_reports <- function(p) dir.exists(p) && length(list.files(p, pattern = "^report\\.gseapy\\..*\\.csv$", recursive = TRUE, full.names = TRUE)) > 0
  candidates <- unique(c(
    sprintf("%s_vs_%s", treatment_value, control_value),
    sprintf("%s_vs_%s", sanitize_filename(treatment_value), sanitize_filename(control_value)),
    sprintf("%s_vs_%s", control_value, treatment_value),
    sprintf("%s_vs_%s", sanitize_filename(control_value), sanitize_filename(treatment_value))
  ))
  paths <- file.path(gseapy_dir, candidates)
  hits <- paths[vapply(paths, has_reports, logical(1))]
  if (length(hits)) return(hits[1])
  dirs <- list.dirs(gseapy_dir, recursive = FALSE, full.names = TRUE)
  dirs_with_reports <- dirs[vapply(dirs, has_reports, logical(1))]
  if (length(dirs_with_reports) == 1) return(dirs_with_reports[1])
  paths[1]
}


gseapy_comparison_rel <- function(treatment_value, control_value) {
  comp_dir <- gseapy_comparison_dir(treatment_value, control_value)
  if (is.null(comp_dir)) return(sprintf("%s_vs_%s", treatment_value, control_value))
  root <- normalizePath(gseapy_dir, winslash = "/", mustWork = FALSE)
  full <- normalizePath(comp_dir, winslash = "/", mustWork = FALSE)
  prefix <- paste0(root, "/")
  if (startsWith(full, prefix)) substring(full, nchar(prefix) + 1) else basename(full)
}

gseapy_report_path <- function(comp_dir, collection_name) {
  if (is.null(comp_dir) || !dir.exists(comp_dir) || is.null(collection_name) || !nzchar(collection_name)) return(NULL)
  direct <- file.path(comp_dir, sprintf("report.gseapy.%s.csv", collection_name))
  if (file.exists(direct)) return(direct)
  files <- list.files(comp_dir, pattern = "^report\\.gseapy\\..*\\.csv$", recursive = TRUE, full.names = TRUE)
  hit <- files[basename(files) == sprintf("report.gseapy.%s.csv", collection_name)]
  if (length(hit)) hit[1] else NULL
}

list_gseapy_collections <- function(comp_dir) {
  if (is.null(comp_dir) || !dir.exists(comp_dir)) return(character(0))
  files <- list.files(comp_dir, pattern = "^report\\.gseapy\\..*\\.csv$", recursive = TRUE, full.names = TRUE)
  collections <- sub("^report\\.gseapy\\.(.*)\\.csv$", "\\1", basename(files))
  sort(unique(collections[nzchar(collections)]))
}

read_gseapy_report <- function(comp_dir, collection_name) {
  path <- gseapy_report_path(comp_dir, collection_name)
  if (is.null(path) || !file.exists(path)) return(NULL)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
}


format_gsea_table <- function(df) {
  if (is.null(df) || !nrow(df)) return(df)
  out <- df
  p_cols <- intersect(c("NOM p-val", "FDR q-val", "FWER p-val"), colnames(out))
  for (nm in p_cols) {
    vals <- suppressWarnings(as.numeric(out[[nm]]))
    out[[nm]] <- ifelse(
      is.na(vals),
      NA_character_,
      ifelse(vals < 1e-3, formatC(vals, format = "e", digits = 3), formatC(vals, format = "f", digits = 4))
    )
  }
  out
}

pathway_pdf_relpath <- function(treatment_value, control_value, collection, pathway_name, heatmap = FALSE) {
  comp_dir <- gseapy_comparison_dir(treatment_value, control_value)
  report <- gseapy_report_path(comp_dir, collection)
  if (is.null(report)) return(NULL)
  folder <- dirname(report)
  files <- list.files(folder, pattern = "\\.pdf$", recursive = TRUE, full.names = TRUE)
  if (identical(folder, comp_dir)) {
    # Older reports store plots directly in the comparison or its GSEA tool folder.
    files <- files[dirname(files) %in% c(folder, file.path(folder, c("gsea", "prerank")))]
  }
  suffix <- if (heatmap) ".heatmap.pdf" else ".pdf"
  expected <- paste0(unique(c(pathway_name, sanitize_filename(pathway_name))), suffix)
  hits <- files[basename(files) %in% expected]
  if (!length(hits)) return(NULL)
  substring(hits[1], nchar(gseapy_dir) + 2L)
}


pdf_preview_url <- function(rel) {
  full_pdf <- file.path(gseapy_dir, rel)
  source <- file.info(full_pdf, extra_cols = FALSE)
  if (is.na(source$size) || source$size <= 0) return(NULL)
  base_rel <- tools::file_path_sans_ext(rel)
  for (ext in c(".png", ".jpg", ".jpeg", ".svg", ".rendered.png")) {
    existing_rel <- paste0(base_rel, ext)
    image <- file.info(file.path(gseapy_dir, existing_rel), extra_cols = FALSE)
    if (!is.na(image$size) && image$size > 0 && image$mtime >= source$mtime) {
      return(result_file_url(gseapy_dir, existing_rel))
    }
  }

  # Imported project files can be read-only. Publish only finished previews,
  # under a new URL for each version of the PDF.
  cache_dir <- file.path(tempdir(), "codespring-gsea-previews")
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, showWarnings = FALSE)) return(NULL)
  key <- digest::digest(list(normalizePath(full_pdf), source$size, as.numeric(source$mtime)), algo = "xxhash64")
  name <- paste0(key, ".png")
  cached <- file.path(cache_dir, name)
  if (file.exists(cached)) return(result_file_url(cache_dir, name))
  staged <- tempfile(tmpdir = cache_dir, fileext = ".png")
  on.exit(unlink(staged), add = TRUE)
  converted <- FALSE
  if (requireNamespace("pdftools", quietly = TRUE)) {
    converted <- tryCatch({
      pdftools::pdf_convert(full_pdf, format = "png", pages = 1, dpi = 300, filenames = staged)
      TRUE
    }, error = function(e) FALSE)
  }
  if (!converted && requireNamespace("magick", quietly = TRUE)) {
    converted <- tryCatch({
      img <- magick::image_read_pdf(full_pdf, pages = 1, density = 300)
      magick::image_write(img, path = staged, format = "png")
      TRUE
    }, error = function(e) FALSE)
  }
  if (!converted && nzchar(Sys.which("pdftoppm"))) {
    converted <- tryCatch(
      system2("pdftoppm", c("-f", "1", "-l", "1", "-png", "-r", "300", "-singlefile",
                             shQuote(full_pdf), shQuote(tools::file_path_sans_ext(staged)))) == 0L,
      error = function(e) FALSE
    )
  }
  if (!converted && nzchar(Sys.which("python3"))) {
    py <- paste(
      "import sys",
      "pdf, out = sys.argv[1], sys.argv[2]",
      "def done():\n    sys.exit(0)",
      "try:\n    import fitz\n    doc = fitz.open(pdf)\n    page = doc.load_page(0)\n    pix = page.get_pixmap(matrix=fitz.Matrix(3, 3), alpha=False)\n    pix.save(out)\n    done()\nexcept Exception:\n    pass",
      "try:\n    import pypdfium2 as pdfium\n    doc = pdfium.PdfDocument(pdf)\n    page = doc[0]\n    bitmap = page.render(scale=3)\n    bitmap.to_pil().save(out)\n    done()\nexcept Exception:\n    pass",
      "try:\n    from pdf2image import convert_from_path\n    imgs = convert_from_path(pdf, dpi=300, first_page=1, last_page=1)\n    imgs[0].save(out)\n    done()\nexcept Exception:\n    pass",
      "sys.exit(1)",
      sep = "\n"
    )
    converted <- tryCatch(
      system2("python3", c("-c", shQuote(py), shQuote(full_pdf), shQuote(staged)), stdout = FALSE, stderr = FALSE) == 0L,
      error = function(e) FALSE
    )
  }
  after <- file.info(full_pdf, extra_cols = FALSE)
  if (!converted || !file.exists(staged) || file.size(staged) <= 0 ||
      !identical(source[c("mtime", "size")], after[c("mtime", "size")])) return(NULL)
  if (!file.rename(staged, cached)) return(NULL)
  result_file_url(cache_dir, name)
}

js_string <- function(x) {
  x <- gsub("\\", "\\\\", x, fixed = TRUE)
  x <- gsub("'", "\\'", x, fixed = TRUE)
  paste0("'", x, "'")
}

pdf_canvas_block <- function(title, rel) {
  canvas_id <- paste0(
    "gsea_pdf_canvas_",
    gsub("[^A-Za-z0-9_]", "_", substr(paste(title, rel, sep = "_"), 1, 80)),
    "_",
    sample.int(.Machine$integer.max, 1)
  )
  status_id <- paste0(canvas_id, "_status")
  render_js <- sprintf(
    "(function() {
      var url = %s;
      var canvasId = %s;
      var statusId = %s;
      function setStatus(message) {
        var el = document.getElementById(statusId);
        if (el) el.textContent = message || '';
      }
      function renderPdf() {
        var canvas = document.getElementById(canvasId);
        if (!canvas) return;
        if (!window.pdfjsLib) {
          setTimeout(renderPdf, 200);
          return;
        }
        window.pdfjsLib.GlobalWorkerOptions.workerSrc = 'https://cdnjs.cloudflare.com/ajax/libs/pdf.js/3.11.174/pdf.worker.min.js';
        window.pdfjsLib.getDocument(url).promise.then(function(pdf) {
          return pdf.getPage(1);
        }).then(function(page) {
          var container = canvas.parentElement;
          var viewport = page.getViewport({ scale: 1 });
          var targetWidth = Math.max(700, container ? container.clientWidth : 900);
          var scale = targetWidth / viewport.width;
          var scaled = page.getViewport({ scale: scale });
          var ratio = window.devicePixelRatio || 1;
          canvas.width = Math.floor(scaled.width * ratio);
          canvas.height = Math.floor(scaled.height * ratio);
          canvas.style.width = Math.floor(scaled.width) + 'px';
          canvas.style.height = Math.floor(scaled.height) + 'px';
          var ctx = canvas.getContext('2d');
          ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
          setStatus('');
          return page.render({ canvasContext: ctx, viewport: scaled }).promise;
        }).catch(function(err) {
          setStatus('Could not render this PDF in the browser. Open the original PDF below.');
        });
      }
      renderPdf();
    })();",
    js_string(rel),
    js_string(canvas_id),
    js_string(status_id)
  )
  tags$div(
    tags$h5(title),
    tags$script(src = "https://cdnjs.cloudflare.com/ajax/libs/pdf.js/3.11.174/pdf.min.js"),
    tags$div(
      style = "width: 100%; overflow-x: auto; border: 1px solid #ddd; background: #fff; margin-bottom: 12px;",
      tags$canvas(id = canvas_id, style = "display: block; max-width: 100%;")
    ),
    tags$p(id = status_id, style = "color: #9a3412;"),
    tags$script(HTML(render_js)),
    tags$p(tags$a(href = rel, download = NA, "Download original PDF"))
  )
}

deseq2_result_dir <- function(label_mode = "gene_id") {
  if (identical(value_or(label_mode, "gene_id"), "gene_name")) deseq2_gene_name_dir else deseq2_dir
}

normalized_counts_path <- function(treatment_value, control_value, label_mode = "gene_id") {
  file.path(deseq2_result_dir(label_mode), sprintf("normalized_counts_%s_vs_%s(ref).txt", treatment_value, control_value))
}

deg_table_path <- function(treatment_value, control_value, label_mode = "gene_id") {
  file.path(deseq2_result_dir(label_mode), sprintf("DEG_%s_vs_%s(ref).txt", treatment_value, control_value))
}

infer_completed_compare_col <- function(treatment_value, control_value) {
  candidates <- comparison_columns[vapply(comparison_columns, function(column) {
    all(c(treatment_value, control_value) %in% as.character(design_df[[column]]))
  }, logical(1))]
  if (length(candidates) == 1L) candidates[[1]] else ""
}

completed_deseq_comparisons <- function() {
  files <- list.files(deseq2_output_dirs, pattern = "^normalized_counts_.*\\(ref\\)\\.txt$", full.names = TRUE)
  rows <- lapply(files, function(path) {
    hit <- regmatches(basename(path), regexec("^normalized_counts_(.*)_vs_(.*)\\(ref\\)\\.txt$", basename(path)))[[1]]
    if (length(hit) != 3L) return(NULL)
    treatment <- hit[[2]]
    control <- hit[[3]]
    deg_path <- file.path(dirname(path), sub("^normalized_counts_", "DEG_", basename(path)))
    sizes <- file.size(c(deg_path, path))
    if (anyNA(sizes) || any(sizes <= 0)) return(NULL)
    compare_col <- infer_completed_compare_col(treatment, control)
    if (!nzchar(compare_col)) return(NULL)
    data.frame(compare_col = compare_col, treatment = treatment, control = control, stringsAsFactors = FALSE)
  })
  rows <- Filter(NROW, rows)
  if (!length(rows)) return(data.frame(compare_col = character(), treatment = character(), control = character()))
  unique(do.call(rbind, rows))
}

completed_gsea_comparisons <- function() {
  dirs <- if (dir.exists(gseapy_dir)) list.dirs(gseapy_dir, recursive = FALSE, full.names = TRUE) else character(0)
  rows <- lapply(dirs, function(path) {
    reports <- list.files(path, pattern = "^report\\.gseapy\\..*\\.csv$", recursive = TRUE, full.names = TRUE)
    reports <- reports[file.exists(reports) & file.info(reports)$size > 0]
    if (!length(reports)) return(NULL)
    hit <- regmatches(basename(path), regexec("^(.*)_vs_(.*)$", basename(path)))[[1]]
    if (length(hit) != 3L) return(NULL)
    treatment <- hit[[2]]
    control <- hit[[3]]
    compare_col <- infer_completed_compare_col(treatment, control)
    if (!nzchar(compare_col)) return(NULL)
    data.frame(compare_col = compare_col, treatment = treatment, control = control, stringsAsFactors = FALSE)
  })
  rows <- Filter(NROW, rows)
  if (!length(rows)) return(data.frame(compare_col = character(), treatment = character(), control = character()))
  unique(do.call(rbind, rows))
}

completed_deseq_catalog <- completed_deseq_comparisons()
completed_gsea_catalog <- completed_gsea_comparisons()
completed_deseq_columns <- unique(completed_deseq_catalog$compare_col)
completed_gsea_columns <- unique(completed_gsea_catalog$compare_col)

completed_treatments <- function(catalog, compare_col) {
  if (!NROW(catalog) || !nzchar(value_or(compare_col, ""))) return(character(0))
  sort(unique(catalog$treatment[catalog$compare_col == compare_col]))
}

completed_controls <- function(catalog, compare_col, treatment) {
  if (!NROW(catalog) || !nzchar(value_or(compare_col, "")) || !nzchar(value_or(treatment, ""))) return(character(0))
  rows <- catalog$compare_col == compare_col & catalog$treatment == treatment
  sort(unique(catalog$control[rows]))
}

deg_table_raw_label_mode <- function(treatment_value, control_value) {
  path <- deg_table_path(treatment_value, control_value, "gene_id")
  if (!file.exists(path) && file.exists(deg_table_path(treatment_value, control_value, "gene_name"))) return("gene_name")
  df <- read_deg_table(path)
  if (is.null(df) || !"gene_label" %in% colnames(df) || !nrow(df)) return("gene_id")
  if (looks_like_gene_id(df$gene_label)) "gene_id" else "gene_name"
}

deg_table_label_choices <- function(treatment_value, control_value) {
  if (!file.exists(deg_table_path(treatment_value, control_value, "gene_id")) &&
      file.exists(deg_table_path(treatment_value, control_value, "gene_name"))) return(c("Gene name" = "gene_name"))
  raw_mode <- deg_table_raw_label_mode(treatment_value, control_value)
  if (identical(raw_mode, "gene_name") && !file.exists(deg_table_path(treatment_value, control_value, "gene_name"))) {
    return(c("Gene name" = "gene_name"))
  }
  available <- available_deseq2_label_modes(treatment_value, control_value)
  if (length(available)) available else c("Gene ID" = "gene_id", "Gene name" = "gene_name")
}

pca_plot_path <- function(compare_col, treatment_value, control_value) {
  file.path(deseq2_dir, sprintf("pca_%s_%s_vs_%s(ref).png", compare_col, treatment_value, control_value))
}

pca_all_plot_path <- function(compare_col) {
  file.path(deseq2_dir, sprintf("pca_all_samples_%s.png", compare_col))
}

read_normalized_counts <- function(path) {
  if (is.null(path) || !length(path) || is.na(path[[1]]) || !nzchar(path[[1]]) || !file.exists(path[[1]])) return(NULL)
  path <- path[[1]]
  df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  first_col <- colnames(df)[1]
  colnames(df)[1] <- "gene_label"
  if ("DESCRIPTION" %in% colnames(df)) {
    df <- df[, c("gene_label", setdiff(colnames(df), c("gene_label", "DESCRIPTION"))), drop = FALSE]
  }
  df[order(df$gene_label), , drop = FALSE]
}

normalized_counts_gene_name_path <- function(treatment_value, control_value) {
  normalized_counts_path(treatment_value, control_value, "gene_name")
}

normalized_counts_raw_label_mode <- function(treatment_value, control_value) {
  path <- normalized_counts_path(treatment_value, control_value, "gene_id")
  if (!file.exists(path) && file.exists(normalized_counts_path(treatment_value, control_value, "gene_name"))) return("gene_name")
  df <- read_normalized_counts(path)
  if (is.null(df) || !"gene_label" %in% colnames(df) || !nrow(df)) return("gene_id")
  if (looks_like_gene_id(df$gene_label)) "gene_id" else "gene_name"
}

normalized_counts_label_choices <- function(treatment_value, control_value) {
  if (identical(configured_species, "maize")) return(c("Gene ID" = "gene_id"))
  if (!file.exists(normalized_counts_path(treatment_value, control_value, "gene_id")) &&
      file.exists(normalized_counts_path(treatment_value, control_value, "gene_name"))) return(c("Gene name" = "gene_name"))
  raw_mode <- normalized_counts_raw_label_mode(treatment_value, control_value)
  if (identical(raw_mode, "gene_name") && !file.exists(normalized_counts_path(treatment_value, control_value, "gene_name"))) {
    return(c("Gene name" = "gene_name"))
  }
  c("Gene ID" = "gene_id", "Gene name" = "gene_name")
}

available_deseq2_label_modes <- function(treatment_value = NULL, control_value = NULL) {
  choices <- c("Gene ID" = "gene_id", "Gene name" = "gene_name")
  keep <- vapply(unname(choices), function(mode) {
    if (!is.null(treatment_value) && !is.null(control_value) && nzchar(treatment_value) && nzchar(control_value)) {
      if (identical(mode, "gene_name")) {
        return(file.exists(deg_table_path(treatment_value, control_value, "gene_name")) ||
          file.exists(normalized_counts_path(treatment_value, control_value, "gene_name")) ||
          file.exists(deg_table_path(treatment_value, control_value, "gene_id")) ||
          file.exists(normalized_counts_path(treatment_value, control_value, "gene_id")))
      }
      return(file.exists(deg_table_path(treatment_value, control_value, "gene_id")) ||
        file.exists(normalized_counts_path(treatment_value, control_value, "gene_id")))
    }
    if (identical(mode, "gene_name")) {
      return(any(vapply(c(deseq2_gene_name_dir, deseq2_dir), function(search_dir) {
        dir.exists(search_dir) && length(list.files(search_dir, pattern = "^(DEG|normalized_counts)_.*\\.txt$", full.names = TRUE)) > 0
      }, logical(1))))
    }
    search_dir <- deseq2_result_dir(mode)
    dir.exists(search_dir) && length(list.files(search_dir, pattern = "^(DEG|normalized_counts)_.*\\.txt$", full.names = TRUE)) > 0
  }, logical(1))
  choices[keep]
}

expression_matrix_from_df <- function(df, sample_ids = samples) {
  if (is.null(df) || !nrow(df)) return(NULL)
  gene_col <- intersect(c("gene_label", "Geneid", "gene_id", "target_id"), colnames(df))[1]
  if (is.na(gene_col)) gene_col <- colnames(df)[1]
  sample_cols <- intersect(sample_ids, colnames(df))
  if (length(sample_cols) < 2) return(NULL)
  mat <- as.matrix(df[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- make.unique(as.character(df[[gene_col]]))
  mat <- mat[rowSums(is.finite(mat), na.rm = TRUE) == ncol(mat), , drop = FALSE]
  mat <- mat[apply(mat, 1, stats::var, na.rm = TRUE) > 0, , drop = FALSE]
  if (nrow(mat) < 2 || ncol(mat) < 2) return(NULL)
  mat
}

draw_pca_plot <- function(mat, metadata, color_col, include_values = character(0), label_samples = TRUE,
                          scale_label = "Variance-stabilized counts") {
  validate(need(!is.null(mat) && ncol(mat) >= 2 && nrow(mat) >= 2, "PCA needs at least two samples and two variable genes/transcripts."))
  metadata <- metadata[match(colnames(mat), metadata$sample), , drop = FALSE]
  metadata$sample <- colnames(mat)
  keep <- rep(TRUE, nrow(metadata))
  color_values <- rep("Samples", nrow(metadata))
  if (nzchar(color_col) && color_col %in% colnames(metadata)) {
    color_values <- as.character(metadata[[color_col]])
    color_values[is.na(color_values) | !nzchar(color_values)] <- "NA"
    selected <- value_or(include_values, character(0))
    selected <- selected[nzchar(selected)]
    if (length(selected)) keep <- keep & color_values %in% selected
  } else {
    color_col <- "Samples"
  }
  color_levels <- sort(unique(color_values))
  colors <- c("#2563a6", "#c2413a", "#17806d", "#7950a6", "#9c6417", "#8f4967", "#527485", "#52525b")
  if (length(color_levels) > length(colors)) {
    colors <- c(colors, grDevices::hcl.colors(length(color_levels) - length(colors), "Dark 3"))
  }
  colors <- stats::setNames(head(colors, length(color_levels)), color_levels)
  mat <- mat[, keep, drop = FALSE]
  color_values <- color_values[keep]
  metadata <- metadata[keep, , drop = FALSE]
  validate(need(ncol(mat) >= 2, "Select at least two samples for PCA."))
  variance <- apply(mat, 1, stats::var)
  variable <- which(is.finite(variance) & variance > 0)
  validate(need(length(variable) >= 2L, "The selected samples need at least two variable features."))
  ranked <- head(variable[order(variance[variable], decreasing = TRUE)], 500L)
  pca <- stats::prcomp(t(mat[ranked, , drop = FALSE]), center = TRUE, scale. = FALSE)
  var_pct <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)
  plot_df <- data.frame(
    sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    color_group = factor(color_values),
    stringsAsFactors = FALSE
  )
  title <- "Sample variation"
  subtitle <- sprintf("%d samples · %d most variable features · %s", ncol(mat), length(ranked), scale_label)
  # A two-sample PCA has only one nonzero component. Preserve a drawable
  # panel at equal scale when the second component is effectively flat.
  pc1_span <- diff(range(plot_df$PC1))
  pc2_range <- range(plot_df$PC2)
  pc2_limits <- if (diff(pc2_range) < 0.1 * pc1_span) mean(pc2_range) + c(-.05, .05) * pc1_span else NULL
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(PC1, PC2, color = color_group)) +
      ggplot2::geom_point(size = 3.8, alpha = 0.9) +
      ggplot2::scale_color_manual(values = colors) +
      ggplot2::coord_equal(ylim = pc2_limits) +
      ggplot2::labs(
        title = title,
        subtitle = subtitle,
        x = sprintf("PC1 (%.1f%%)", var_pct[1]),
        y = sprintf("PC2 (%.1f%%)", var_pct[2]),
        color = color_col
      ) +
      ggplot2::theme_classic(base_family = "sans") +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 18, color = "#17202f"),
        plot.subtitle = ggplot2::element_text(size = 12, color = "#657084"),
        axis.title = ggplot2::element_text(face = "bold", color = "#17202f"),
        axis.text = ggplot2::element_text(color = "#334155"),
        legend.position = "right",
        legend.title = ggplot2::element_text(face = "bold"),
        panel.grid.major = ggplot2::element_line(color = "#e6edf5", linewidth = 0.3),
        panel.grid.minor = ggplot2::element_blank()
      )
    if (isTRUE(label_samples)) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = sample), size = 3.2, color = "#17202f", min.segment.length = 0, box.padding = 0.35, point.padding = 0.25, seed = 8)
      } else {
        p <- p + ggplot2::geom_text(ggplot2::aes(label = sample), vjust = -0.8, size = 3)
      }
    }
    print(p)
  } else {
    plot(plot_df$PC1, plot_df$PC2, pch = 19, col = colors[as.character(plot_df$color_group)], xlab = sprintf("PC1 (%.1f%%)", var_pct[1]), ylab = sprintf("PC2 (%.1f%%)", var_pct[2]), main = title, sub = subtitle)
    if (isTRUE(label_samples)) text(plot_df$PC1, plot_df$PC2, labels = plot_df$sample, pos = 3, cex = 0.8)
    legend("topright", legend = levels(plot_df$color_group), col = colors[levels(plot_df$color_group)], pch = 19, bty = "n")
  }
}

read_deg_table <- function(path) {
  if (!file.exists(path)) return(NULL)
  df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, row.names = 1)
  df <- cbind(gene_label = rownames(df), df, stringsAsFactors = FALSE)
  rownames(df) <- NULL
  df
}

sort_deg_table <- function(df, sort_mode = "original", p_col = "padj") {
  if (is.null(df) || !nrow(df) || identical(sort_mode, "original")) return(df)
  if (!("log2FoldChange" %in% colnames(df)) || !(p_col %in% colnames(df))) return(df)
  lfc <- suppressWarnings(as.numeric(df$log2FoldChange))
  pvals <- suppressWarnings(as.numeric(df[[p_col]]))
  lfc[is.na(lfc)] <- 0
  pvals[is.na(pvals)] <- Inf
  direction_priority <- if (identical(sort_mode, "down")) ifelse(lfc < 0, 0, 1) else ifelse(lfc > 0, 0, 1)
  df[order(direction_priority, pvals, -abs(lfc)), , drop = FALSE]
}

format_deg_table <- function(df) {
  if (is.null(df) || !nrow(df)) return(df)
  out <- df
  for (nm in c("pvalue", "padj")) {
    if (nm %in% colnames(out)) {
      vals <- out[[nm]]
      out[[nm]] <- ifelse(
        is.na(vals),
        NA_character_,
        ifelse(vals < 1e-3, formatC(vals, format = "e", digits = 3), formatC(vals, format = "f", digits = 4))
      )
    }
  }
  out
}

vst_from_raw_counts <- function(df, sample_ids) {
  if (!requireNamespace("DESeq2", quietly = TRUE) || !nrow(df)) return(NULL)
  sample_ids <- intersect(sample_ids, names(df)[-1L])
  if (length(sample_ids) < 2L || !all(vapply(df[sample_ids], is.numeric, logical(1)))) return(NULL)
  counts <- as.matrix(df[, sample_ids, drop = FALSE])
  genes <- trimws(as.character(df[[1]]))
  if (anyNA(genes) || any(!nzchar(genes)) || any(!is.finite(counts) | counts < 0 | counts != floor(counts))) return(NULL)
  counts <- rowsum(counts, genes, reorder = FALSE)
  counts <- counts[rowSums(counts) >= 10, , drop = FALSE]
  if (nrow(counts) < 2L || any(colSums(counts) == 0)) return(NULL)
  metadata <- data.frame(row.names = colnames(counts))
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, metadata, ~1)
  SummarizedExperiment::assay(DESeq2::varianceStabilizingTransformation(dds, blind = TRUE))
}

heatmap_theme_options <- function(style) {
  style <- value_or(style, "publication")
  if (identical(style, "minimal")) return(list(palette = "blue_red", border = "none"))
  if (identical(style, "compact")) return(list(palette = "gray_red", border = "none"))
  if (identical(style, "labeled")) return(list(palette = "blue_red", border = "light"))
  if (identical(style, "contrast")) return(list(palette = "green_purple", border = "light"))
  list(palette = "blue_red", border = "none")
}

heatmap_palette_colors <- function(style, theme = "publication") {
  if (identical(value_or(style, "theme"), "theme")) {
    style <- heatmap_theme_options(theme)$palette
  }
  if (identical(style, "viridis")) return(grDevices::hcl.colors(100, "viridis"))
  if (identical(style, "magma")) return(grDevices::hcl.colors(100, "magma"))
  if (identical(style, "green_purple")) return(colorRampPalette(c("#1b7837", "white", "#762a83"))(100))
  if (identical(style, "navy_orange")) return(colorRampPalette(c("#2c7bb6", "white", "#d7191c"))(100))
  if (identical(style, "gray_red")) return(colorRampPalette(c("#3b3b3b", "white", "#b2182b"))(100))
  colorRampPalette(c("#2166ac", "white", "#b2182b"))(100)
}

heatmap_color_breaks <- function(mat, colors) {
  vals <- as.numeric(mat)
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(seq(-1, 1, length.out = length(colors) + 1))
  lo <- min(vals, na.rm = TRUE)
  hi <- max(vals, na.rm = TRUE)
  if (!is.finite(lo) || !is.finite(hi) || identical(lo, hi)) {
    lo <- lo - 1
    hi <- hi + 1
  }
  if (lo < 0 && hi > 0) {
    lim <- max(abs(c(lo, hi)))
    return(seq(-lim, lim, length.out = length(colors) + 1))
  }
  seq(lo, hi, length.out = length(colors) + 1)
}

heatmap_border_color <- function(style, theme = "publication") {
  if (identical(value_or(style, "theme"), "theme")) {
    style <- heatmap_theme_options(theme)$border
  }
  if (identical(style, "light")) "#d9d9d9" else NA
}

heatmap_font_family <- function(style) {
  style <- value_or(style, "sans")
  if (style %in% c("sans", "serif")) style else "sans"
}

heatmap_default_size <- function(n_genes) {
  # Leave room for the title, sample labels and dendrogram, then grow with
  # the matrix. Both previews and exports support heights up to 24 inches.
  c(8.5, min(24, max(7, 7.5 + (n_genes - 20) * 0.07)))
}

heatmap_gene_font <- function(row_pitch_pt) {
  # Allow a little breathing room between rows and cap large type on short lists.
  size <- min(14, 5 + 0.38 * row_pitch_pt, 0.82 * row_pitch_pt)
  max(6, floor(size * 2) / 2)
}

volcano_palette_colors <- function(style) {
  style <- value_or(style, "publication")
  if (identical(style, "minimal")) {
    return(c(nonsig = "#b8bec6", up = "#d95f02", down = "#1b9e77"))
  }
  if (identical(style, "colorblind")) {
    return(c(nonsig = "#b9b9b9", up = "#d55e00", down = "#0072b2"))
  }
  if (identical(style, "dark")) {
    return(c(nonsig = "#667085", up = "#ff6b6b", down = "#4dabf7"))
  }
  if (identical(style, "soft")) {
    return(c(nonsig = "#c8cdd4", up = "#c44e52", down = "#4c72b0"))
  }
  c(nonsig = "#aeb6c2", up = "#b2182b", down = "#2166ac")
}

volcano_theme_options <- function(style) {
  style <- value_or(style, "publication")
  if (identical(style, "dark")) {
    return(list(bg = "#111827", fg = "#f9fafb", grid = "#374151", axis = "#e5e7eb"))
  }
  if (identical(style, "minimal")) {
    return(list(bg = "#ffffff", fg = "#202020", grid = "#eeeeee", axis = "#444444"))
  }
  list(bg = "#ffffff", fg = "#202020", grid = "#e6e9ef", axis = "#3a3a3a")
}

prepare_volcano_df <- function(df, p_col, p_cutoff, lfc_cutoff) {
  if (is.null(df) || !nrow(df) || !("log2FoldChange" %in% colnames(df)) || !(p_col %in% colnames(df))) {
    return(NULL)
  }
  pvals <- suppressWarnings(as.numeric(df[[p_col]]))
  lfc <- suppressWarnings(as.numeric(df$log2FoldChange))
  genes <- as.character(df$gene_label)
  keep <- is.finite(pvals) & pvals >= 0 & pvals <= 1 & is.finite(lfc)
  out <- data.frame(
    gene_label = genes[keep],
    log2FoldChange = lfc[keep],
    pvalue_metric = pvals[keep],
    neg_log10_p = -log10(pmax(pvals[keep], .Machine$double.xmin)),
    stringsAsFactors = FALSE
  )
  colored <- out$pvalue_metric <= p_cutoff & abs(out$log2FoldChange) >= lfc_cutoff
  out$status <- rep("Other", nrow(out))
  out$status[colored & out$log2FoldChange > 0] <- "Up"
  out$status[colored & out$log2FoldChange < 0] <- "Down"
  out
}

volcano_label_rows <- function(plot_df, mode, manual_genes, max_labels, p_cutoff, lfc_cutoff) {
  named <- !is.na(plot_df$gene_label) & nzchar(plot_df$gene_label)
  if (identical(mode, "none")) return(integer())
  if (identical(mode, "manual")) return(which(named & plot_df$gene_label %in% manual_genes))
  eligible <- which(named & plot_df$pvalue_metric <= p_cutoff & abs(plot_df$log2FoldChange) >= lfc_cutoff)
  ranked <- eligible[order(plot_df$pvalue_metric[eligible], -abs(plot_df$log2FoldChange[eligible]), plot_df$gene_label[eligible])]
  head(ranked, max_labels)
}

draw_volcano_plot <- function(plot_df, label_rows, title, p_col, p_cutoff, lfc_cutoff, style, palette_style,
                              point_size, point_alpha, label_size, show_thresholds, show_grid, font_family, y_limits = NULL) {
  validate(need(!is.null(plot_df) && nrow(plot_df) > 0, "No differential expression rows are available for this volcano plot."))
  pal <- volcano_palette_colors(palette_style)
  theme <- volcano_theme_options(style)
  label_hits <- plot_df[label_rows, , drop = FALSE]
  # Keep highlighted points visible above the background genes in dense comparisons.
  plot_df <- plot_df[order(plot_df$status != "Other"), , drop = FALSE]
  x_title <- expression(log[2]~"fold change")
  y_title <- if (p_col == "padj") expression(-log[10]~"adjusted p-value") else expression(-log[10]~"p-value")
  title <- paste(strwrap(title, width = max(18, floor(grDevices::dev.size("in")[1L] * 7))), collapse = "\n")
  if (!is.null(y_limits)) {
    visible <- label_hits$neg_log10_p >= y_limits[1] & label_hits$neg_log10_p <= y_limits[2]
    label_hits <- label_hits[visible, , drop = FALSE]
  }

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    plot_df$status <- factor(plot_df$status, levels = c("Down", "Other", "Up"))
    label_hits$status <- factor(label_hits$status, levels = c("Down", "Other", "Up"))
    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = log2FoldChange, y = neg_log10_p, color = status)
    )
    p <- p + ggplot2::theme_classic(base_family = font_family, base_size = 11)
    if (!is.null(y_limits)) {
      p <- p + ggplot2::scale_y_continuous(expand = c(0, 0)) +
        ggplot2::coord_cartesian(ylim = y_limits)
    }
    if (isTRUE(show_grid)) {
      p <- p + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(color = theme$grid, linewidth = 0.25),
                              panel.grid.minor = ggplot2::element_blank())
    } else {
      p <- p + ggplot2::theme(panel.grid = ggplot2::element_blank())
    }
    if (isTRUE(show_thresholds)) {
      p <- p +
        ggplot2::geom_vline(xintercept = unique(c(-lfc_cutoff, lfc_cutoff)), color = "#8a939a", linetype = "dashed", linewidth = 0.35)
      if (p_cutoff > 0) {
        p <- p + ggplot2::geom_hline(yintercept = -log10(p_cutoff), color = "#8a939a", linetype = "dashed", linewidth = 0.35)
      }
    }
    p <- p +
      ggplot2::geom_point(alpha = point_alpha, size = point_size, shape = 16) +
      ggplot2::scale_color_manual(
        values = c("Down" = pal[["down"]], "Other" = pal[["nonsig"]], "Up" = pal[["up"]]),
        breaks = c("Down", "Other", "Up"), labels = c(Down = "Downregulated", Other = "Other genes", Up = "Upregulated")
      ) +
      ggplot2::labs(
        title = title,
        x = x_title,
        y = y_title,
        color = NULL
      ) +
      ggplot2::theme(
        plot.background = ggplot2::element_rect(fill = theme$bg, color = NA),
        panel.background = ggplot2::element_rect(fill = theme$bg, color = NA),
        axis.text = ggplot2::element_text(color = theme$axis),
        axis.line = ggplot2::element_line(color = theme$axis, linewidth = 0.35),
        axis.ticks = ggplot2::element_line(color = theme$axis, linewidth = 0.35),
        axis.title = ggplot2::element_text(color = theme$fg),
        plot.title.position = "plot",
        plot.title = ggplot2::element_text(color = theme$fg, face = "bold", hjust = 0, size = 14),
        plot.margin = ggplot2::margin(8, 12, 8, 8),
        legend.position = "top",
        legend.justification = "left",
        legend.text = ggplot2::element_text(color = theme$fg),
        legend.background = ggplot2::element_rect(fill = theme$bg, color = NA)
      )
    if (nrow(label_hits) && requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        data = label_hits,
        ggplot2::aes(label = gene_label),
        color = theme$fg,
        size = label_size, family = font_family,
        box.padding = 0.35,
        point.padding = 0.2,
        min.segment.length = 0,
        segment.color = "#7f8792",
        segment.alpha = 0.7,
        segment.size = 0.25,
        max.overlaps = Inf,
        seed = 8,
        force = 2.5,
        force_pull = 0.35
      )
    } else if (nrow(label_hits)) {
      p <- p + ggplot2::geom_text(data = label_hits, ggplot2::aes(label = gene_label),
        vjust = -0.65, color = theme$fg, size = label_size, family = font_family)
    }
    print(p)
    return(invisible(p))
  }

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(bg = theme$bg, fg = theme$fg, col.axis = theme$axis, col.lab = theme$fg, col.main = theme$fg, family = font_family)
  par(mar = c(5, 5, 4.5, 2) + 0.1)

  x <- plot_df$log2FoldChange
  y <- plot_df$neg_log10_p
  xlim <- range(c(x, -lfc_cutoff, lfc_cutoff), finite = TRUE)
  ylim <- range(c(0, y), finite = TRUE)
  xpad <- max(0.5, diff(xlim) * 0.08)
  ypad <- max(0.5, diff(ylim) * 0.08)
  xlim <- xlim + c(-xpad, xpad)
  ylim <- if (is.null(y_limits)) c(0, ylim[2] + ypad) else y_limits
  if (!is.null(y_limits)) par(yaxs = "i")

  plot(x, y, type = "n", xlim = xlim, ylim = ylim, xlab = x_title,
       ylab = y_title, main = title, cex.main = 1.15, font.main = 2, bty = "l")
  if (isTRUE(show_grid)) abline(h = pretty(ylim), col = theme$grid, lwd = 0.8)
  if (isTRUE(show_thresholds)) {
    abline(v = c(-lfc_cutoff, lfc_cutoff), col = "#7f8792", lty = 2, lwd = 1.1)
    if (p_cutoff > 0) abline(h = -log10(p_cutoff), col = "#7f8792", lty = 2, lwd = 1.1)
  }
  cols <- rep(pal[["nonsig"]], nrow(plot_df))
  cols[plot_df$status == "Up"] <- pal[["up"]]
  cols[plot_df$status == "Down"] <- pal[["down"]]
  points(x, y, pch = 16, col = adjustcolor(cols, alpha.f = point_alpha), cex = point_size / 2)
  if (nrow(label_hits)) {
    text(label_hits$log2FoldChange, label_hits$neg_log10_p, labels = label_hits$gene_label,
         pos = 3, cex = label_size / 4, col = theme$fg, xpd = FALSE)
  }
  visible <- intersect(c("Down", "Other", "Up"), plot_df$status)
  legend("topright", legend = c(Down = "Downregulated", Other = "Other genes", Up = "Upregulated")[visible],
      col = c(Down = pal[["down"]], Other = pal[["nonsig"]], Up = pal[["up"]])[visible],
      pch = 16, bty = "n", text.col = theme$fg, cex = 0.85)
}

make_enrichr_gene_lists <- function(df, p_col, p_cutoff, lfc_cutoff, gene_map = NULL) {
  if (is.null(df) || !nrow(df) || !(p_col %in% colnames(df)) || !("log2FoldChange" %in% colnames(df))) {
    return(list(up = character(0), down = character(0)))
  }
  pvals <- suppressWarnings(as.numeric(df[[p_col]]))
  lfc <- suppressWarnings(as.numeric(df$log2FoldChange))
  genes <- as.character(df$gene_label)
  if (looks_like_gene_id(genes)) {
    conv <- convert_gene_labels(genes, gene_map)
    genes <- conv$values
  }
  keep <- !is.na(genes) & nzchar(genes) & !is.na(pvals) & !is.na(lfc)
  up <- genes[keep & pvals <= p_cutoff & lfc >= lfc_cutoff]
  down <- genes[keep & pvals <= p_cutoff & lfc <= (-lfc_cutoff)]
  list(up = unique(up), down = unique(down))
}

qc_subtabs <- list(
  tabPanel(
    "Initial QC",
    sidebarLayout(
      sidebarPanel(
        width = 2,
        selectInput("sample", "Sample", choices = samples, selected = first_or_null(samples), selectize = FALSE),
        div(`data-qc-project` = qc_project_key, onchange = paste(
          "if (event.target.id === 'show_trimmed' && event.isTrusted) {",
          "Shiny.setInputValue('qc_mode_choice', {project: this.dataset.qcProject,",
          "sample: document.getElementById('sample').value, trimmed: event.target.checked}, {priority: 'event'}); }"
        ), checkboxInput("show_trimmed", "Show Cutadapt-trimmed QC", value = FALSE)),
        tags$hr(),
        helpText("This tab renders FastQC and FastQ Screen HTML reports for both reads.")
      ),
      mainPanel(
        width = 10,
        uiOutput("qc_status_ui"),
        tabsetPanel(
          tabPanel("R1 FastQC", uiOutput("r1_fastqc_ui")),
          tabPanel("R1 Screen", uiOutput("r1_screen_ui")),
          tabPanel("R2 FastQC", uiOutput("r2_fastqc_ui")),
          tabPanel("R2 Screen", uiOutput("r2_screen_ui"))
        )
      )
    )
  ),
  tabPanel(
    "STAR",
    sidebarLayout(
      sidebarPanel(
        selectInput("star_sample", "STAR sample", choices = character(0), selectize = FALSE),
        selectInput("star_sample_sort_col", "Sort sample columns by", choices = comparison_columns, selected = if ("treatment" %in% comparison_columns) "treatment" else first_or_null(comparison_columns), selectize = FALSE),
        tags$hr(),
        helpText("Compact alignment metrics pulled from STAR summary output.")
      ),
      mainPanel(
        uiOutput("star_status_ui"),
        h4("Alignment Summary Across Samples"),
        table_widget("star_summary_table"),
        download_table_button("download_star_summary", "Download STAR summary"),
        tags$hr(style = "margin: 10px 0 8px 0;"),
        h4(style = "margin-top: 0;", "Selected Sample"),
        tableOutput("star_sample_table"),
        download_table_button("download_star_sample", "Download selected STAR sample")
      )
    )
  ),
  tabPanel(
    "FeatureCounts QC",
    sidebarLayout(
      sidebarPanel(
        selectInput("featurecounts_qc_sample", "FeatureCounts sample", choices = character(0), selectize = FALSE),
        selectInput("featurecounts_qc_sample_sort_col", "Sort sample columns by", choices = comparison_columns, selected = if ("treatment" %in% comparison_columns) "treatment" else first_or_null(comparison_columns), selectize = FALSE)
      ),
      mainPanel(
        uiOutput("featurecounts_qc_status_ui"),
        h4("FeatureCounts Summary Across Samples"),
        table_widget("featurecounts_summary_table"),
        download_table_button("download_featurecounts_summary", "Download FeatureCounts summary"),
        tags$hr(style = "margin: 10px 0 8px 0;"),
        h4(style = "margin-top: 0;", "Selected Sample"),
        tableOutput("featurecounts_sample_table"),
        download_table_button("download_featurecounts_sample", "Download selected FeatureCounts sample")
      )
    )
  )
)

counts_subtabs <- list(
  tabPanel(
    "Raw Counts",
    sidebarLayout(
      sidebarPanel(
        selectizeInput("gene_query", "Search gene", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body")),
        uiOutput("featurecounts_label_mode_ui"),
        uiOutput("featurecounts_convert_ui"),
        tags$hr(),
        helpText("Search the raw featureCounts matrix. Gene-name mode saves a converted table in the counts folder and combines duplicate gene names by summing counts.")
      ),
      mainPanel(
        uiOutput("featurecounts_status_ui"),
        tabsetPanel(
          tabPanel("Gene matrix", table_widget("gene_search_table"),
                   download_table_button("download_raw_counts_table", "Download raw counts table")),
          tabPanel("Sample totals", tags$p(class = "tiny-note", "Library totals and detected features are calculated from the original raw count matrix."),
                   table_widget("rna_library_table"),
                   download_table_button("download_rna_library_totals", "Download sample totals"))
        )
      )
    )
  )
)

kallisto_filter_columns <- c("gene_symbol", "transcript_name", "transcript_id", "gene_id")
counts_subtabs <- c(
  counts_subtabs,
  list(
    if (optional_quantifiers_enabled) tabPanel(
      "RSEM",
      sidebarLayout(
        sidebarPanel(
          selectInput("rsem_type", "Show", choices = c("Genes" = "genes", "Isoforms" = "isoforms"), selected = "genes", selectize = FALSE),
          selectInput("rsem_metric", "Metric", choices = c("TPM", "expected_count", "FPKM"), selected = "TPM", selectize = FALSE),
          selectInput("rsem_label_mode", "Gene label", choices = c("Gene ID" = "gene_id", "Gene name" = "gene_name"), selected = "gene_id", selectize = FALSE),
          uiOutput("rsem_convert_ui"),
          selectizeInput("rsem_query", "Select gene/transcript of interest", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body")),
          actionButton("rsem_load_matrix", "Load RSEM matrix", class = "btn-primary"),
          tags$hr(),
          helpText("Loads saved RSEM matrices from the counts folder. Gene-name conversion writes a new matrix file beside the original.")
        ),
        mainPanel(
          h4("RSEM Matrix"),
          uiOutput("rsem_status_ui"),
          table_widget("rsem_table"),
          download_table_button("download_rsem_table", "Download RSEM table")
        )
      )
    ) else NULL,
    tabPanel(
      "DESeq2 Normalized Counts",
      sidebarLayout(
        sidebarPanel(
          selectInput(
            "deseq_compare_col",
            "Comparison column",
            choices = completed_deseq_columns,
            selected = if ("treatment" %in% completed_deseq_columns) "treatment" else first_or_null(completed_deseq_columns), selectize = FALSE),
          uiOutput("deseq_treatment_ui"),
          uiOutput("deseq_control_ui"),
          uiOutput("deseq_label_mode_ui"),
          selectizeInput("deseq_gene_query", "Select gene", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body")),
          uiOutput("deseq_convert_ui"),
          tags$hr(),
          helpText("Shows DESeq2 normalized counts for the selected comparison.")
        ),
        mainPanel(
          uiOutput("deseq_status_ui"),
          table_widget("deseq_counts_table"),
          download_table_button("download_deseq_counts_table", "Download DESeq2 counts table")
        )
      )
    ),
    if (optional_quantifiers_enabled) tabPanel(
      "Kallisto",
      sidebarLayout(
        sidebarPanel(
          radioButtons(
            "kallisto_view_mode",
            "View mode",
            choices = c("Single sample matrix" = "sample", "Transcript matrix view" = "matrix"),
            selected = "matrix"
          ),
          conditionalPanel(
            "input.kallisto_view_mode == 'sample'",
            selectInput("kallisto_sample", "Kallisto sample", choices = kallisto_sample_names, selected = first_or_null(kallisto_sample_names), selectize = FALSE),
            selectInput("kallisto_sample_filter_col", "Filter by", choices = c("All transcripts" = "all", kallisto_filter_columns), selected = "all", selectize = FALSE),
            selectizeInput("kallisto_sample_filter_value", "Select value", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body"))
          ),
          conditionalPanel(
            "input.kallisto_view_mode == 'matrix'",
            selectInput("kallisto_matrix_metric", "Matrix", choices = c("TPM" = "tpm", "Estimated counts" = "est_counts"), selected = "tpm", selectize = FALSE),
            selectInput("kallisto_label_mode", "Label", choices = c("Transcript ID" = "target_id", "Gene name" = "gene_name"), selected = "target_id", selectize = FALSE),
            uiOutput("kallisto_convert_ui"),
            selectInput("kallisto_filter_col", "Filter by", choices = c("All rows" = "all", "target_id", "gene_name", "transcript_id", "gene_id", "gene_symbol"), selected = "all", selectize = FALSE),
            selectizeInput("kallisto_filter_value", "Select value", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body")),
            tags$div(class = "tiny-note", "Kallisto matrix view reads saved matrices from the counts folder.")
          ),
          actionButton("kallisto_load_table", "Load Kallisto table", class = "btn-primary"),
          tags$hr(),
          helpText("Single sample matrix shows transcript-level abundance for one sample. Transcript matrix view shows matching transcripts across all samples.")
        ),
        mainPanel(
          h4("Kallisto Transcript Abundance"),
          uiOutput("kallisto_status_ui"),
          table_widget("kallisto_table"),
          download_table_button("download_kallisto_table", "Download Kallisto table")
        )
      )
    ) else NULL
  )
)
counts_subtabs <- Filter(Negate(is.null), counts_subtabs)

rna_overview_tab <- tabPanel(
  "Overview",
  br(),
  div(
    class = "results-actions",
    span(class = "updated-note", "Live summary of saved pipeline outputs"),
    actionButton("refresh_rna_results", "Refresh results", class = "btn-primary")
  ),
  uiOutput("rna_overview_metrics"),
  h4("Sample progress"),
  tags$p(class = "muted-note", "The same live sample-by-step visualization shown on the Progress page."),
  uiOutput("rna_overview_sample_progress_ui")
)

rna_files_tab <- tabPanel(
  "Files",
  br(),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      uiOutput("rna_file_tool_ui"),
      selectInput("rna_file_kind", "File type", choices = c("All types", "Tables", "Figures", "Reports", "Other"), selectize = FALSE),
      uiOutput("rna_file_sample_ui"),
      downloadButton("download_rna_file_catalog", "Download file catalog"),
      downloadButton("download_selected_rna_file", "Download selected file", style = "display:none;"),
      tags$hr(),
      helpText("Download a file or copy its path from the Actions menu.")
    ),
    mainPanel(
      width = 9,
      div(class = "rna-files-table-shell", table_widget("rna_files_table")),
      tags$script(HTML("Shiny.addCustomMessageHandler('rna-trigger-file-download', function(){ var link = document.getElementById('download_selected_rna_file'); if (link) link.click(); });"))
    )
  )
)

app_tabs <- list(
  rna_overview_tab,
  tabPanel("QC", do.call(tabsetPanel, qc_subtabs)),
  tabPanel("Counts", do.call(tabsetPanel, c(list(id = "counts_subtab"), counts_subtabs))),
  tabPanel(
    "Differential Expression",
    sidebarLayout(
      sidebarPanel(
        selectInput(
          "deg_compare_col",
          "Comparison column",
          choices = completed_deseq_columns,
          selected = if ("treatment" %in% completed_deseq_columns) "treatment" else first_or_null(completed_deseq_columns), selectize = FALSE),
        uiOutput("deg_treatment_ui"),
        uiOutput("deg_control_ui"),
        selectizeInput("deg_gene_query", "Select gene", choices = NULL, selected = NULL, multiple = FALSE, options = list(dropdownParent = "body")),
        uiOutput("deg_label_mode_ui"),
        uiOutput("deg_convert_ui"),
        selectInput("deg_p_col", "P-value column", choices = c("padj", "pvalue"), selected = "padj", selectize = FALSE),
        numericInput("deg_p_cutoff", "P-value cutoff", value = 0.05, min = 0, max = 1, step = 0.001),
        numericInput("deg_lfc_cutoff", "Absolute log2FC cutoff", value = 0, min = 0, step = 0.1),
        helpText("These cutoffs only build the Enrichr up/down gene lists below; they do not filter the DEG table."),
        selectInput(
          "deg_sort_mode",
          "Sort DEGs",
          choices = c(
            "Upregulated genes at top" = "up",
            "Downregulated genes at top" = "down"
          ),
          selected = "up", selectize = FALSE)
      ),
      mainPanel(
        uiOutput("deg_status_ui"),
        tags$div(
          style = "max-height: 620px; overflow-y: auto; overflow-x: auto;",
          table_widget("deg_table")
        ),
        tags$hr(),
        tags$div(
          style = "display: flex; justify-content: space-between; align-items: center;",
          h4("Upregulated Genes For Enrichr"),
          tags$a(href = "https://maayanlab.cloud/Enrichr/", target = "_blank", "Open Enrichr")
        ),
        tags$p("Copy this list, open Enrichr, and paste the genes into a new submission."),
        textAreaInput("deg_up_genes", NULL, value = "", width = "100%", height = "180px"),
        tags$div(
          style = "display: flex; justify-content: space-between; align-items: center;",
          h4("Downregulated Genes For Enrichr"),
          tags$a(href = "https://maayanlab.cloud/Enrichr/", target = "_blank", "Open Enrichr")
        ),
        tags$p("Copy this list, open Enrichr, and paste the genes into a new submission."),
        textAreaInput("deg_down_genes", NULL, value = "", width = "100%", height = "180px")
      )
    )
  ),
  tabPanel(
    "Plots",
    sidebarLayout(
      sidebarPanel(
        conditionalPanel(
          "input.plot_subtab != 'PCA'",
          selectInput(
            "plot_compare_col",
            "Comparison column",
            choices = completed_deseq_columns,
            selected = if ("treatment" %in% completed_deseq_columns) "treatment" else first_or_null(completed_deseq_columns), selectize = FALSE),
          uiOutput("plot_treatment_ui"),
          uiOutput("plot_control_ui"),
          uiOutput("plot_deseq_label_mode_ui")
        ),
        conditionalPanel(
          "input.plot_subtab == 'PCA'",
          uiOutput("pca_source_ui"),
          selectInput(
            "pca_color_col",
            "Color by",
            choices = c("None" = "__none__", setNames(comparison_columns, comparison_columns)),
            selected = if ("treatment" %in% comparison_columns) "treatment" else "__none__", selectize = FALSE),
          uiOutput("pca_include_values_ui"),
          checkboxInput("pca_label_samples", "Label samples", value = TRUE)
        ),
        conditionalPanel(
          "input.plot_subtab == 'Volcano'",
          selectInput("volcano_p_col", "P-value for both cutoffs", choices = c("Adjusted p-value (padj)" = "padj", "Raw p-value" = "pvalue"), selected = "padj", selectize = FALSE),
          tags$fieldset(class = "volcano-control-group",
            tags$legend("Point colors"),
            div(class = "volcano-cutoffs",
              numericInput("volcano_p_cutoff", "Maximum p-value", value = 0.05, min = 0, max = 1, step = "any"),
              numericInput("volcano_lfc_cutoff", "Minimum |log2FC|", value = 1, min = 0, step = "any")),
            checkboxInput("volcano_show_thresholds", "Show color cutoff lines", value = TRUE)),
          tags$fieldset(class = "volcano-control-group",
            tags$legend("Gene labels"),
            selectInput(
              "volcano_label_mode",
              "Label selection",
              choices = c("Top genes passing label cutoffs" = "top", "Select genes manually" = "manual", "No labels" = "none"),
              selected = "top", selectize = FALSE),
            conditionalPanel(
              "input.volcano_label_mode == 'manual'",
              selectizeInput("volcano_label_genes", "Genes to label", choices = NULL, selected = NULL, multiple = TRUE, options = list(dropdownParent = "body"))
            ),
            conditionalPanel(
              "input.volcano_label_mode == 'top'",
              div(class = "volcano-cutoffs",
                numericInput("volcano_label_p_cutoff", "Maximum p-value", value = 0.05, min = 0, max = 1, step = "any"),
                numericInput("volcano_label_lfc_cutoff", "Minimum |log2FC|", value = 1, min = 0, step = "any")),
              numericInput("volcano_max_labels", "Maximum labels", value = 8, min = 0, max = 100, step = 1)
            )),
          tags$fieldset(class = "volcano-control-group",
            tags$legend("Y-axis range"),
            checkboxInput("volcano_auto_y", "Automatic limits", value = TRUE),
            conditionalPanel("input.volcano_auto_y === false",
              div(class = "volcano-cutoffs",
                numericInput("volcano_y_min", "Minimum −log10(p)", value = 0, min = 0, step = "any"),
                numericInput("volcano_y_max", "Maximum −log10(p)", value = 10, min = 0, step = "any")))),
          tags$details(class = "volcano-options",
            tags$summary("Plot appearance"),
            selectInput(
              "volcano_style",
              "Volcano style",
              choices = c("Clean publication" = "publication", "Minimal" = "minimal", "Dark" = "dark", "Colorblind" = "colorblind", "Soft" = "soft"),
              selected = "publication", selectize = FALSE),
            selectInput(
              "volcano_palette",
              "Volcano colors",
              choices = c("Publication" = "publication", "Minimal" = "minimal", "Dark" = "dark", "Colorblind" = "colorblind", "Soft" = "soft"),
              selected = "publication", selectize = FALSE),
            numericInput("volcano_point_size", "Point size", value = 1.4, min = 0.2, max = 8, step = 0.1),
            numericInput("volcano_point_alpha", "Point opacity", value = 0.72, min = 0.1, max = 1, step = 0.05),
            numericInput("volcano_label_size", "Label size", value = 3, min = 0.5, max = 8, step = 0.1),
            selectInput(
              "volcano_font_family",
              "Font family",
              choices = c("Sans" = "sans", "Serif" = "serif", "Mono" = "mono"),
              selected = "sans", selectize = FALSE),
            checkboxInput("volcano_show_grid", "Show grid", value = FALSE))
        ),
        conditionalPanel(
          "input.plot_subtab == 'Heatmap'",
          radioButtons(
            "heatmap_gene_mode",
            "Heatmap genes",
            choices = c("Select genes manually" = "manual", "Top up/down DEGs" = "topdeg"),
            selected = "topdeg"
          ),
          selectInput(
            "heatmap_source",
            "Heatmap values",
            choices = c("DESeq2 normalized counts" = "deseq", "RSEM TPM" = "rsem"),
            selected = "deseq", selectize = FALSE),
          conditionalPanel(
            "input.heatmap_gene_mode == 'manual'",
            selectizeInput("heatmap_genes", "Genes to plot", choices = NULL, selected = NULL, multiple = TRUE, options = list(dropdownParent = "body"))
          ),
          conditionalPanel(
            "input.heatmap_gene_mode == 'topdeg'",
            selectInput("heatmap_rank_p_col", "Rank by p-value column", choices = c("padj", "pvalue"), selected = "padj", selectize = FALSE),
            numericInput("heatmap_total_genes", "Total genes", value = 20, min = 2, step = 2),
            checkboxInput("heatmap_equal_split", "Equal numbers of up and down", value = TRUE)
          ),
          selectizeInput(
            "heatmap_annotation_cols",
            "Column annotations",
            choices = comparison_columns,
            selected = if ("treatment" %in% comparison_columns) "treatment" else character(0),
            multiple = TRUE, options = list(dropdownParent = "body")),
          checkboxInput("heatmap_cluster_rows", "Cluster rows", value = TRUE),
          checkboxInput("heatmap_cluster_cols", "Cluster columns", value = TRUE),
          conditionalPanel(
            "!input.heatmap_cluster_cols",
            selectInput(
              "heatmap_order_col",
              "Order samples by",
              choices = comparison_columns,
              selected = if ("treatment" %in% comparison_columns) "treatment" else comparison_columns[1], selectize = FALSE)
          ),
          checkboxInput("heatmap_scale_rows", "Scale heatmap rows", value = TRUE),
          selectInput(
            "heatmap_theme",
            "Heatmap style",
            choices = c("Clean publication" = "publication", "Minimal" = "minimal", "Compact" = "compact", "Fully labeled" = "labeled", "High contrast" = "contrast"),
            selected = "publication", selectize = FALSE),
          selectInput(
            "heatmap_palette",
            "Heatmap colors",
            choices = c("Use style default" = "theme", "Blue-white-red" = "blue_red", "Viridis" = "viridis", "Magma" = "magma", "Green-white-purple" = "green_purple", "Blue-white-red vivid" = "navy_orange", "Gray-white-red" = "gray_red"),
            selected = "theme", selectize = FALSE),
          selectInput(
            "heatmap_border_style",
            "Cell borders",
            choices = c("Use style default" = "theme", "None" = "none", "Light grid" = "light"),
            selected = "theme", selectize = FALSE),
          selectInput(
            "heatmap_font_family",
            "Font family",
            choices = c("Sans" = "sans", "Serif" = "serif"),
            selected = "sans", selectize = FALSE),
          selectInput("heatmap_row_font_size", "Gene label size", choices = c("Automatic" = "auto", "Small" = 7, "Medium" = 9, "Large" = 11, "XL" = 13), selected = "auto", selectize = FALSE),
          selectInput("heatmap_col_font_size", "Sample label size", choices = c("Automatic" = "auto", "Small" = 8, "Medium" = 10, "Large" = 12, "XL" = 14), selected = "auto", selectize = FALSE),
          selectInput("heatmap_col_angle", "Sample label angle", choices = c("0" = "0", "45" = "45", "90" = "90", "315" = "315"), selected = "45", selectize = FALSE),
          checkboxInput("heatmap_show_row_names", "Show gene labels", value = TRUE),
          selectInput("heatmap_show_col_names", "Sample labels",
            choices = c("Show when they fit" = "auto", "Show all" = "show", "Hide" = "hide"),
            selected = "auto", selectize = FALSE),
          checkboxInput("heatmap_show_annotation_names", "Show annotation track labels", value = FALSE),
          selectInput("heatmap_distance", "Clustering distance", choices = c("Euclidean" = "euclidean", "Correlation" = "correlation", "Manhattan" = "manhattan"), selected = "euclidean", selectize = FALSE),
          selectInput("heatmap_cluster_method", "Clustering method", choices = c("Complete" = "complete", "Average" = "average", "Single" = "single", "Ward D2" = "ward.D2"), selected = "complete", selectize = FALSE)
        )
      ),
      mainPanel(
        uiOutput("plot_status_ui"),
        tabsetPanel(
          id = "plot_subtab",
          tabPanel("PCA",
            div(class = "rna-figure rna-figure-standard", plotOutput("pca_plot", height = "100%")),
            conditionalPanel("output.rna_has_deseq_results", plot_export_controls("pca", c(8, 6)))),
          tabPanel("Volcano",
            div(class = "rna-comparison-figure",
              plotOutput("deg_volcano_plot", height = "auto"),
              conditionalPanel("output.rna_has_deseq_results", plot_export_controls("volcano", volcano_figure_size)))),
          tabPanel("Heatmap",
            div(class = "rna-comparison-figure",
              plotOutput("deg_heatmap_plot", height = "auto"),
              conditionalPanel("output.rna_has_deseq_results", plot_export_controls("heatmap", heatmap_default_size(20)))))
        )
      )
    )
  ),
  tabPanel(
    "GSEA",
        sidebarLayout(
          sidebarPanel(
            selectInput(
              "gsea_compare_col",
              "Comparison column",
              choices = completed_gsea_columns,
              selected = if ("treatment" %in% completed_gsea_columns) "treatment" else first_or_null(completed_gsea_columns), selectize = FALSE),
            uiOutput("gsea_treatment_ui"),
            uiOutput("gsea_control_ui"),
            uiOutput("gsea_collection_ui"),
            uiOutput("gsea_pathway_ui"),
            tags$hr(),
            helpText("Select a tested comparison, then a pathway collection and pathway to view GSEA outputs.")
          ),
          mainPanel(
            uiOutput("gsea_status_ui"),
            h4("Pathway enrichment"),
            fluidRow(column(4, selectInput("gsea_chart_fdr", "Maximum FDR", c("0.05" = .05, "0.25" = .25, "All tested" = 1), selectize = FALSE)),
                     column(4, selectInput("gsea_chart_direction", "Enrichment", c("Both directions" = "both", "Positive NES" = "up", "Negative NES" = "down"), selectize = FALSE)),
                     column(4, selectInput("gsea_chart_limit", "Maximum pathways shown", c(10, 20, 30), selectize = FALSE))),
            uiOutput("gsea_chart_ui"),
            conditionalPanel("output.gsea_chart_available", plot_export_controls("gsea")),
            uiOutput("gsea_summary_plots_ui"),
            tags$hr(),
            tabsetPanel(
              tabPanel(
                "All Pathways",
                tags$div(
                  style = "max-height: 520px; overflow-y: auto; overflow-x: auto;",
                  table_widget("gsea_all_pathways_table")
                ),
                downloadButton("download_gsea_report", "Download full pathway report")
              ),
              tabPanel(
                "Individual Pathway",
                table_widget("gsea_pathway_table"),
                tags$hr(),
                uiOutput("gsea_pathway_plots_ui")
              )
            )
          )
        )
  ),
  rna_files_tab
)

ui <- fluidPage(
  tags$head(
    tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    tags$style(HTML("
      body {
        background:
          radial-gradient(circle at top left, rgba(64, 142, 255, 0.18), transparent 34%),
          radial-gradient(circle at top right, rgba(24, 196, 140, 0.14), transparent 28%),
          linear-gradient(180deg, #f4f7fb 0%, #edf2f7 100%);
        color: #10233a;
        font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
      }
      .container-fluid {
        max-width: 1600px;
        padding: 24px 28px 36px 28px;
      }
      .app-shell {
        background: rgba(255, 255, 255, 0.72);
        border: 1px solid rgba(255, 255, 255, 0.9);
        box-shadow: 0 18px 45px rgba(30, 57, 90, 0.12);
        backdrop-filter: blur(14px);
        -webkit-backdrop-filter: blur(14px);
        border-radius: 28px;
        overflow: hidden;
      }
      .hero {
        position: relative;
        padding: 42px 40px 34px 40px;
        background:
          linear-gradient(135deg, rgba(8, 41, 84, 0.96) 0%, rgba(12, 69, 132, 0.92) 54%, rgba(20, 132, 107, 0.86) 100%);
        color: white;
      }
      .hero:after {
        content: '';
        position: absolute;
        inset: 0;
        background:
          radial-gradient(circle at 85% 18%, rgba(255,255,255,0.16), transparent 20%),
          radial-gradient(circle at 18% 120%, rgba(255,255,255,0.10), transparent 24%);
        pointer-events: none;
      }
      .hero-kicker {
        font-size: 14px;
        opacity: 0.88;
        margin-bottom: 10px;
      }
      .hero-title {
        font-size: 40px;
        line-height: 1.08;
        font-weight: 800;
        margin: 0 0 10px 0;
      }
      .hero-subtitle {
        max-width: 880px;
        font-size: 15px;
        line-height: 1.6;
        opacity: 0.92;
        margin: 0;
      }
      .hero-topbar {
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 20px;
      }
      .hero-copy {
        min-width: 0;
      }
      .hero-logos {
        display: flex;
        align-items: center;
        gap: 28px;
        flex-shrink: 0;
      }
      .hero-logo {
        height: 168px;
        width: auto;
        object-fit: contain;
        background: transparent !important;
        border: none !important;
        padding: 0;
        border-radius: 0;
        box-shadow: none !important;
      }
      .main-tabs {
        padding: 20px 22px 26px 22px;
      }
      .results-actions {
        display: flex;
        justify-content: flex-end;
        align-items: center;
        gap: 12px;
        margin-bottom: 14px;
      }
      .updated-note, .muted-note {
        color: #536a82;
      }
      .metric-grid {
        display: grid;
        grid-template-columns: repeat(4, minmax(150px, 1fr));
        gap: 14px;
        margin-bottom: 24px;
      }
      .metric-card {
        background: #ffffff;
        border: 1px solid #dbe5f0;
        border-top: 4px solid #2f78c4;
        border-radius: 10px;
        box-shadow: 0 5px 14px rgba(15, 45, 75, 0.07);
        padding: 16px;
      }
      .metric-card.tone-green { border-top-color: #15936f; }
      .metric-card.tone-gold { border-top-color: #d39116; }
      .metric-card.tone-purple { border-top-color: #805ad5; }
      .metric-card span, .metric-card small {
        display: block;
        color: #60758b;
      }
      .metric-card strong {
        display: block;
        color: #10233a;
        font-size: 25px;
        margin: 5px 0;
      }
      .main-tabs > .tabbable > .nav-tabs {
        border-bottom: none;
        display: flex;
        flex-wrap: wrap;
        gap: 10px;
        margin-bottom: 18px;
      }
      .main-tabs > .tabbable > .nav-tabs > li {
        margin-bottom: 0;
      }
      .main-tabs > .tabbable > .nav-tabs > li > a {
        border: none !important;
        border-radius: 999px !important;
        background: rgba(255,255,255,0.8);
        color: #27425f !important;
        font-weight: 700;
        padding: 11px 18px;
        box-shadow: 0 6px 16px rgba(28, 54, 88, 0.08);
        transition: all 0.18s ease;
      }
      .main-tabs > .tabbable > .nav-tabs > li.active > a,
      .main-tabs > .tabbable > .nav-tabs > li.active > a:hover,
      .main-tabs > .tabbable > .nav-tabs > li.active > a:focus {
        background: linear-gradient(135deg, #0f62c6, #19a974) !important;
        color: white !important;
        box-shadow: 0 10px 22px rgba(24, 95, 185, 0.28);
      }
      .main-tabs > .tabbable > .nav-tabs > li > a:hover {
        background: rgba(240, 247, 255, 0.98) !important;
        transform: translateY(-1px);
      }
      .tab-content .tabbable > .nav-tabs {
        border-bottom: none;
        display: inline-flex;
        flex-wrap: wrap;
        gap: 8px;
        margin: 6px 0 18px 0;
        padding: 8px;
        background: rgba(237, 244, 251, 0.95);
        border: 1px solid rgba(209, 223, 239, 0.95);
        border-radius: 18px;
      }
      .tab-content .tabbable > .nav-tabs > li {
        margin-bottom: 0;
      }
      .tab-content .tabbable > .nav-tabs > li > a {
        border: none !important;
        border-radius: 14px !important;
        background: transparent;
        color: #48627d !important;
        font-weight: 700;
        padding: 10px 14px;
        box-shadow: none;
        transition: all 0.16s ease;
      }
      .tab-content .tabbable > .nav-tabs > li.active > a,
      .tab-content .tabbable > .nav-tabs > li.active > a:hover,
      .tab-content .tabbable > .nav-tabs > li.active > a:focus {
        background: linear-gradient(135deg, #ffffff, #f4f9ff) !important;
        color: #143150 !important;
        box-shadow: 0 8px 16px rgba(35, 63, 99, 0.10);
      }
      .tab-content .tabbable > .nav-tabs > li > a:hover {
        background: rgba(255,255,255,0.65) !important;
        transform: none;
      }
      .tab-content {
        padding-top: 6px;
      }
      .well, .sidebar-panel, .main-panel, .panel, .tabbable > .tab-content {
        background: transparent;
        border: none;
        box-shadow: none;
      }
      .row > .col-sm-4 > .well,
      .row > .col-sm-3 > .well,
      .row > .col-md-4 > .well,
      .row > .col-md-3 > .well {
        background: rgba(248, 251, 255, 0.96);
        border: 1px solid rgba(197, 215, 236, 0.9);
        border-radius: 22px;
        padding: 20px 18px;
        box-shadow: inset 0 1px 0 rgba(255,255,255,0.9);
      }
      .row > .col-sm-8,
      .row > .col-sm-9,
      .row > .col-md-8,
      .row > .col-md-9 {
        background: rgba(255,255,255,0.86);
        border: 1px solid rgba(214, 225, 238, 0.95);
        border-radius: 22px;
        padding: 20px 22px;
        box-shadow: 0 10px 26px rgba(32, 56, 84, 0.08);
      }
      .form-control, .selectize-input, .selectize-control.single .selectize-input, textarea {
        border-radius: 14px !important;
        border: 1px solid #d7e0ea !important;
        box-shadow: none !important;
        min-height: 46px;
        padding-top: 10px;
        padding-bottom: 10px;
        font-size: 15px !important;
      }
      .selectize-dropdown, .selectize-input, .form-control {
        font-size: 15px;
      }
      .control-label {
        font-size: 13px;
        text-transform: uppercase;
        letter-spacing: 0.08em;
        color: #5a7088;
        margin-bottom: 8px;
      }
      .btn, .btn-default, .btn-primary {
        border: none !important;
        border-radius: 14px !important;
        background: linear-gradient(135deg, #0f62c6, #15936f) !important;
        color: white !important;
        font-weight: 700;
        padding: 10px 16px;
        box-shadow: 0 10px 20px rgba(17, 94, 177, 0.22);
        transition: transform 0.16s ease, box-shadow 0.16s ease;
      }
      .btn:hover {
        transform: translateY(-1px);
        box-shadow: 0 12px 24px rgba(17, 94, 177, 0.28);
      }
      h4, h5 {
        color: #18314e;
        font-weight: 800;
        letter-spacing: -0.02em;
        font-size: 22px;
      }
      table {
        background: white;
        border-radius: 16px;
        overflow: hidden;
      }
      table.dataTable thead th {
        background: #edf4fb !important;
        color: #304a66 !important;
      }
      table.dataTable thead th,
      table.dataTable tbody td {
        border-right: 1px solid #c7d6e8 !important;
      }
      table.dataTable thead th:first-child,
      table.dataTable tbody td:first-child {
        border-left: 1px solid #c7d6e8 !important;
      }
      table.dataTable thead tr:first-child th {
        border-bottom: 1px solid #aac2de !important;
      }
      table.dataTable tbody tr:nth-child(odd) {
        background: rgba(246, 250, 255, 0.9) !important;
      }
      table.dataTable {
        table-layout: fixed;
      }
      table.dataTable tbody td, table.dataTable thead th {
        white-space: nowrap;
        overflow: hidden;
        text-overflow: ellipsis;
        min-width: 118px;
        max-width: 118px;
      }
      table.dataTable tbody td:first-child, table.dataTable thead th:first-child {
        min-width: 150px;
        max-width: 190px;
      }
      .dataTables_wrapper .dataTables_scrollHead {
        position: sticky;
        top: 0;
        z-index: 10;
      }
      .table > thead > tr > th {
        background: #edf4fb;
        color: #304a66;
        border-bottom: none;
        font-size: 14px;
        text-transform: uppercase;
        letter-spacing: 0.06em;
        padding-top: 14px !important;
        padding-bottom: 14px !important;
      }
      .table > tbody > tr:nth-child(odd) {
        background: rgba(246, 250, 255, 0.9);
      }
      .table > tbody > tr > td {
        border-top: 1px solid #ecf1f6;
        font-size: 15px;
        line-height: 1.45;
        color: #22384f;
        padding-top: 12px !important;
        padding-bottom: 12px !important;
      }
      iframe, img, embed {
        border-radius: 18px;
        background: white;
        box-shadow: 0 8px 22px rgba(32, 56, 84, 0.10);
      }
      .qc-report-frame {
        display: block;
        width: 100%;
        max-width: 100%;
        min-width: 0;
      }
      .container-fluid {
        max-width: 1920px;
        padding: 10px 12px 18px 12px;
      }
      .main-tabs {
        padding: 10px 12px 14px 12px;
      }
      .main-tabs > .tabbable > .nav-tabs {
        margin-bottom: 8px;
      }
      .tab-content {
        padding-top: 0;
      }
      .row > .col-sm-8,
      .row > .col-sm-9,
      .row > .col-md-8,
      .row > .col-md-9 {
        padding: 10px 12px;
        border-radius: 14px;
      }
      .row > .col-sm-4 > .well,
      .row > .col-sm-3 > .well,
      .row > .col-md-4 > .well,
      .row > .col-md-3 > .well {
        padding: 12px 12px;
        border-radius: 14px;
      }
      iframe, img, embed {
        border-radius: 10px;
        box-shadow: 0 4px 12px rgba(32, 56, 84, 0.08);
      }
      .shiny-plot-output {
        max-width: 100%;
      }

      /* Dropdown visibility hardening */
      .selectize-control,
      .selectize-control.single,
      .selectize-control.multi {
        position: relative;
        z-index: 30;
        margin-bottom: 12px;
      }
      .form-group:has(.selectize-control.dropdown-active),
      .selectize-control.dropdown-active {
        position: relative;
        z-index: 100000 !important;
      }
      .selectize-input,
      .selectize-input input,
      select.form-control,
      .form-control option {
        color: #132033 !important;
        background: #ffffff !important;
      }
      select.form-control {
        color: #132033 !important;
        background-color: #ffffff !important;
        border: 1px solid #cfd9e6 !important;
        border-radius: 8px !important;
      }
      .selectize-dropdown {
        z-index: 100000 !important;
        background: #ffffff !important;
        color: #132033 !important;
        border: 1px solid #b9c9dc !important;
        box-shadow: 0 14px 30px rgba(20,38,64,.18) !important;
      }
      .selectize-dropdown-content {
        background: #ffffff !important;
        color: #132033 !important;
        max-height: 320px !important;
        overflow-y: auto !important;
      }
      .selectize-dropdown .option,
      .selectize-dropdown .optgroup-header,
      .selectize-dropdown [data-selectable] {
        color: #132033 !important;
        background: #ffffff !important;
        opacity: 1 !important;
        padding: 8px 12px !important;
        line-height: 1.3 !important;
      }
      .selectize-dropdown .option.active,
      .selectize-dropdown [data-selectable].active {
        color: #07111f !important;
        background: #e8f2ff !important;
      }
      .selectize-dropdown .option:hover,
      .selectize-dropdown [data-selectable]:hover {
        color: #07111f !important;
        background: #edf7f4 !important;
      }
      .tab-content,
      .tab-pane,
      .main-panel,
      .sidebar-panel,
      .well,
      .form-group {
        overflow: visible;
      }
      
      .table-scroll-shell {
        width: 100%;
        max-width: 100%;
        overflow: auto;
        -webkit-overflow-scrolling: touch;
        border-radius: 16px;
      }
      .table-scroll-shell .dataTables_wrapper,
      .dataTables_length,
      .dataTables_filter,
      .dataTables_info,
      .dataTables_paginate {
        margin: 8px 0;
        color: #48627d;
        font-size: 13px;
      }
      .dataTables_paginate .paginate_button {
        border-radius: 8px !important;
        border: 1px solid #d7e0ea !important;
        background: #ffffff !important;
        color: #27425f !important;
        margin: 0 2px !important;
      }
      .dataTables_paginate .paginate_button.current {
        background: linear-gradient(135deg, #0f62c6, #15936f) !important;
        color: white !important;
        border-color: transparent !important;
      }
      .dataTables_wrapper {
        width: 100%;
        max-width: 100%;
        overflow-x: auto;
        overflow-y: visible;
      }
      .dataTables_scroll {
        width: 100%;
        max-width: 100%;
        overflow-x: auto;
      }
      .dataTables_scrollBody {
        max-height: min(62vh, 650px) !important;
        overflow: auto !important;
      }
      .rna-files-table-shell {
        width: 100%;
        max-width: 100%;
        overflow-x: auto;
        padding: 2px 2px 12px;
      }
      .rna-files-table-shell .dataTables_wrapper {
        min-width: 100%;
        overflow: visible;
      }
      .rna-files-table-shell .dataTables_scroll {
        overflow-x: auto !important;
        padding-bottom: 8px;
      }
      .rna-files-table-shell .dataTables_scrollBody {
        overflow-x: scroll !important;
        scrollbar-gutter: stable;
      }
      .rna-files-table-shell table.dataTable {
        table-layout: auto !important;
        width: 100%;
      }
      .rna-files-table-shell table.dataTable td {
        padding: 8px 10px;
        vertical-align: middle;
      }
      .rna-files-table-shell table.dataTable td:nth-child(3) {
        white-space: normal;
        overflow-wrap: anywhere;
        min-width: 12ch;
      }
      .volcano-control-group {
        min-width: 0; padding: 12px; margin: 16px 0;
        border: 1px solid #cddedb; border-radius: 10px; background: white;
      }
      .volcano-control-group legend {
        width: auto; margin: 0; padding: 0 5px; border: 0;
        color: #254a48; font-size: 15px; font-weight: 650;
      }
      .volcano-cutoffs { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(110px, 100%), 1fr)); gap: 0 10px; }
      .volcano-control-group .form-group:last-child { margin-bottom: 0; }
      .volcano-options { border-top: 1px solid #ccdbd8; padding: 10px 0; }
      .volcano-options summary { cursor: pointer; font-weight: 650; }
      .volcano-options[open] summary { margin-bottom: 12px; }
      .rna-figure { min-width: 0; padding: 8px; background: white; border: 1px solid #d2dfdd; border-radius: 12px; }
      .rna-figure-standard { height: clamp(350px, 58vh, 620px); }
      .rna-comparison-figure { width: 100%; max-width: 1120px; margin: 10px auto 0; }
      .rna-comparison-figure > .shiny-plot-output img {
        display: block; max-width: 100%; height: auto; margin: auto;
        border: 0; border-radius: 0; box-shadow: none;
      }
      .rna-comparison-figure .plot-export { margin-top: 10px; border-top: 1px solid #dce4e6; }
      .rna-figure .shiny-plot-output img { display: block; max-width: 100%; height: auto; margin: auto; }
      .plot-export { display: grid; gap: 10px; padding: 12px 0; }
      .plot-export-actions { display: flex; flex-wrap: wrap; gap: 8px; }
      .plot-export summary { cursor: pointer; font-weight: 600; }
      .plot-export-settings { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(130px, 100%), 1fr)); gap: 10px; margin-top: 8px; }
      .plot-export-settings .form-group { width: 100%; margin: 0; }
      .rna-file-actions summary { cursor: pointer; color: #215951; font-weight: 650; }
      .rna-file-actions[open] summary { margin-bottom: 6px; }
      .rna-file-actions .btn-xs { white-space: nowrap; margin: 2px 0; }
      .tab-pane,
      .tab-content,
      .main-panel,
      .col-sm-8,
      .col-sm-9,
      .col-md-8,
      .col-md-9 {
        min-width: 0;
        max-width: 100%;
      }
      .shiny-html-output {
        max-width: 100%;
      }
      .shiny-html-output:has(> table) {
        overflow-x: auto;
      }
      .shiny-html-output > table,
      .table {
        min-width: max-content;
      }
      .shiny-notification {
        border-radius: 14px;
        box-shadow: 0 10px 30px rgba(26, 49, 78, 0.18);
      }
      .help-block, .helpText, p {
        color: #536a82;
        font-size: 15px;
        line-height: 1.6;
      }
      @media (max-width: 900px) {
        .container-fluid {
          padding: 12px;
        }
        .hero {
          padding: 28px 22px;
        }
        .hero-title {
          font-size: 32px;
        }
        .hero-topbar {
          flex-direction: column;
          align-items: flex-start;
        }
        .main-tabs {
          padding: 14px 12px 18px 12px;
        }
        .metric-grid { grid-template-columns: repeat(auto-fit, minmax(min(140px, 100%), 1fr)); }
      }
    ")),
    tags$script(HTML("
      window.cslBindFastqcLinks = function(frame) {
        try {
          var doc = frame.contentDocument || frame.contentWindow.document;
          if (!doc || doc.documentElement.dataset.cslFastqcBound === '1') return;
          doc.documentElement.dataset.cslFastqcBound = '1';
          doc.addEventListener('click', function(event) {
            var link = event.target.closest ? event.target.closest('a[href^=\"#\"]') : null;
            if (!link) return;
            var id = decodeURIComponent((link.getAttribute('href') || '').slice(1));
            if (!id) return;
            var named = doc.getElementsByName(id);
            var target = doc.getElementById(id) || (named.length ? named[0] : null);
            if (!target) return;
            event.preventDefault();
            event.stopPropagation();
            target.scrollIntoView({behavior: 'smooth', block: 'start'});
          }, true);
        } catch (error) {
          console.warn('Could not bind FastQC section links', error);
        }
      };
    "))
  ),
  div(
    class = "app-shell",
    div(
      class = "hero",
      div(
        class = "hero-topbar",
        div(
          class = "hero-copy",
          h1(class = "hero-title", "RNA-seq Results Explorer"),
          div(class = "hero-kicker", "Developed by CSHL's Bioinformatics Shared Resource")
        ),
        div(
          class = "hero-logos",
          if (!is.null(logo_csl_path)) tags$img(class = "hero-logo", src = file.path("logo_csl_asset", basename(logo_csl_path))),
          if (!is.null(logo_path)) tags$img(class = "hero-logo", src = file.path("logo_asset", basename(logo_path)))
        )
      )
    ),
    div(
      class = "main-tabs",
      do.call(tabsetPanel, c(list(id = "main_tabs"), app_tabs))
    )
  )
)

server <- function(input, output, session) {
  # Project switches reuse the input IDs. Release the previous project's observers.
  if (is.function(session$userData$csl_stop_rna_viewer)) session$userData$csl_stop_rna_viewer()
  observers <- list()
  session$userData$csl_stop_rna_viewer <- function() {
    for (observer in observers) observer$destroy()
    observers <<- list()
    session$userData$csl_live_rna_results <- FALSE
  }
  track_observer <- function(observer) {
    observers[[length(observers) + 1L]] <<- observer
    invisible(observer)
  }
  observe <- function(...) {
    caller <- parent.frame()
    track_observer(shiny::observe(..., env = caller))
  }
  observeEvent <- function(...) {
    caller <- parent.frame()
    track_observer(shiny::observeEvent(..., event.env = caller, handler.env = caller))
  }
  gtf_cache <- reactiveValues(mouse = NULL, human = NULL, maize = NULL)
  session$userData$csl_live_rna_results <- TRUE
  rna_result_files_state <- reactiveVal(rna_result_files)
  stamps <- reactiveValues()
  result_stamp <- function(group) stamps[[group]]
  observe({
    parent_tab <- input$web_main_tabs
    if (!is.null(parent_tab) && !identical(parent_tab, "Results Explorer")) return()
    input$refresh_rna_results
    invalidateLater(20000, session)
    current <- rna_result_stamps()
    for (group in names(current)) stamps[[group]] <- current[[group]]
  })
  observe({
    req(identical(input$main_tabs, "Overview") || identical(input$main_tabs, "Files"))
    parent_tab <- input$web_main_tabs
    if (!is.null(parent_tab) && !identical(parent_tab, "Results Explorer")) return()
    input$refresh_rna_results
    reactiveValuesToList(stamps)
    rna_result_files_state(rna_result_file_catalog(sample_ids = samples))
  })
  output$rna_overview_metrics <- renderUI({
    files <- rna_result_files_state()
    div(class = "metric-grid",
      div(class = "metric-card tone-blue", span("Disk space"), strong(human_bytes(sum(files$Bytes, na.rm = TRUE))), tags$small("Total size of result files")),
      div(class = "metric-card tone-green", span("Samples"), strong(format(length(samples), big.mark = ",")), tags$small("Saved design matrix")),
      div(class = "metric-card tone-gold", span("Counted genes"), strong(format(NROW(nonzero_counts()), big.mark = ",")), tags$small("Nonzero featureCounts rows")),
      div(class = "metric-card tone-purple", span("Result files"), strong(format(NROW(files), big.mark = ",")), tags$small("Files under the project data folder"))
    )
  })
  keep_choice <- function(id, choices, default = first_or_null(choices)) {
    chosen <- isolate(input[[id]])
    if (length(chosen) == 1L && chosen %in% choices) chosen else default
  }
  completed_deseq_catalog <- reactive({
    result_stamp("deseq")
    completed_deseq_comparisons()
  })
  completed_gsea_catalog <- reactive({
    result_stamp("gsea")
    completed_gsea_comparisons()
  })
  update_comparison_columns <- function(ids, catalog) {
    choices <- unique(catalog$compare_col)
    default <- if ("treatment" %in% choices) "treatment" else first_or_null(choices)
    for (id in ids) updateSelectInput(session, id, choices = choices, selected = keep_choice(id, choices, default))
  }
  observe(update_comparison_columns(c("deseq_compare_col", "deg_compare_col", "plot_compare_col"), completed_deseq_catalog()))
  observe(update_comparison_columns("gsea_compare_col", completed_gsea_catalog()))
  output$rna_has_deseq_results <- reactive(NROW(completed_deseq_catalog()) > 0L)
  outputOptions(output, "rna_has_deseq_results", suspendWhenHidden = FALSE)
  selected_rna_download_path <- reactiveVal("")
  pending_rna_delete_path <- reactiveVal("")

  register_plot_export <- function(id, draw, default_name, default_size) {
    prefix <- paste0("export_", id, "_")
    settings <- function() {
      format <- value_or(input[[paste0(prefix, "format")]], "png")
      validate(need(format %in% c("png", "pdf"), "Choose PNG or PDF."))
      inches <- comparison_figure_inches(input[[paste0(prefix, "width")]], input[[paste0(prefix, "height")]], default_size())
      dpi <- value_or(input[[paste0(prefix, "dpi")]], 300)
      if (identical(format, "png")) {
        validate(need(is.finite(dpi) && dpi >= 72 && dpi <= 600, "Choose a PNG resolution from 72 to 600 DPI."),
                 need(prod(inches) * dpi^2 <= 45e6, "Reduce the PNG size or resolution, or choose PDF."))
      }
      list(format = format, width = inches[[1L]], height = inches[[2L]], dpi = dpi)
    }
    filename <- function() {
      format <- settings()$format
      custom <- sanitize_filename(input[[paste0(prefix, "filename")]])
      custom <- sub("\\.(png|pdf)$", "", custom, ignore.case = TRUE)
      custom <- substr(sub("^\\.+", "", custom), 1L, 140L)
      if (!nzchar(custom)) return(download_filename(default_name(), format))
      paste0(custom, ".", format)
    }
    write_plot <- function(path) {
      options <- settings()
      if (identical(options$format, "png")) {
        # Use the same raster device and initialization as renderPlot().
        return(shiny::plotPNG(draw, filename = path, width = round(options$width * options$dpi),
                              height = round(options$height * options$dpi), res = options$dpi))
      }
      pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
      pdf_device(path, width = options$width, height = options$height)
      device <- grDevices::dev.cur()
      on.exit(grDevices::dev.off(device), add = TRUE)
      draw()
    }
    output[[paste0(prefix, "download")]] <- downloadHandler(filename = filename, content = write_plot)
    observeEvent(input[[paste0(prefix, "save")]], {
      tryCatch({
        root <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
        separate_folder <- nzchar(plot_export_dir)
        project_folder <- file.path(root, "figures")
        folder <- if (separate_folder) path.expand(plot_export_dir) else project_folder
        if (!startsWith(folder, "/")) stop("Choose an absolute path for the server export folder.")
        dir.create(folder, recursive = TRUE, showWarnings = FALSE, mode = if (separate_folder) "0700" else "0777")
        if (!dir.exists(folder)) stop("Could not open the figure export folder.")
        folder <- normalizePath(folder, winslash = "/", mustWork = TRUE)
        inside_results <- identical(folder, root) || startsWith(folder, paste0(root, "/"))
        if ((separate_folder && inside_results) || (!separate_folder && !identical(folder, project_folder))) {
          stop("Could not open the project's figures folder.")
        }
        path <- file.path(folder, filename())
        if (file.exists(path)) stop("A figure with this name is already saved. Choose another filename in Export settings.")
        staging <- tempfile(".figure-", tmpdir = folder)
        tryCatch({
          write_plot(staging)
          if (!suppressWarnings(file.link(staging, path))) {
            stop("Could not save this figure. Check permissions or choose another filename.")
          }
        }, finally = unlink(staging))
        if (!separate_folder) rna_result_files_state(rna_result_file_catalog(sample_ids = samples))
        display_path <- if (separate_folder) path else file.path("figures", basename(path))
        showNotification(paste("Saved to", display_path), type = "message")
      }, error = function(error) {
        message <- conditionMessage(error)
        if (!nzchar(message)) message <- "Open a plot with results before saving."
        showNotification(message, type = "error")
      })
    }, ignoreInit = TRUE)
  }

  validated_rna_result_file <- function(path, must_exist = TRUE) {
    path <- trimws(as.character(value_or(path, ""))[1])
    if (!nzchar(path)) return("")
    root <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
    candidate <- normalizePath(path, winslash = "/", mustWork = must_exist)
    inside <- identical(candidate, root) || startsWith(candidate, paste0(root, "/"))
    if (!inside || dir.exists(candidate) || (must_exist && !file.exists(candidate))) return("")
    candidate
  }

  rna_file_tools <- reactive({
    available <- sort(unique(rna_result_files_state()$Tool))
    order <- c("Cutadapt", "FastQC", "FastQ Screen", "STAR", "featureCounts", "Count matrices", "DESeq2", "GSEA", "RSEM", "Kallisto", "MultiQC")
    c(intersect(order, available), setdiff(available, order))
  })
  selected_rna_file_tool <- reactive({
    tools <- rna_file_tools()
    if (!length(tools)) return("")
    selected <- value_or(input$rna_file_tool, "")
    if (selected %in% tools) selected else tools[[1L]]
  })
  output$rna_file_tool_ui <- renderUI({
    tools <- rna_file_tools()
    if (!length(tools)) return(tags$p("No result files are available yet."))
    selectInput("rna_file_tool", "Tool", choices = tools, selected = isolate(selected_rna_file_tool()), selectize = FALSE)
  })
  rna_files_for_tool <- reactive({
    files <- rna_result_files_state()
    files[files$Tool == selected_rna_file_tool(), , drop = FALSE]
  })
  output$rna_file_sample_ui <- renderUI({
    available <- sort(unique(rna_files_for_tool()$Sample))
    selected <- value_or(isolate(input$rna_file_sample), "all")
    if (!selected %in% c("all", available)) selected <- "all"
    selectInput("rna_file_sample", "Sample", choices = c("All samples / project-level" = "all", stats::setNames(available, available)), selected = selected, selectize = FALSE)
  })
  rna_files_filtered <- reactive({
    files <- rna_files_for_tool()
    extension <- tolower(tools::file_ext(sub("\\.gz$", "", files$File, ignore.case = TRUE)))
    kind <- ifelse(extension %in% c("txt", "tsv", "csv", "xls", "xlsx"), "Tables",
                   ifelse(extension %in% c("svg", "png", "pdf", "jpg"), "Figures",
                          ifelse(extension %in% c("htm", "html"), "Reports", "Other")))
    selected_kind <- value_or(input$rna_file_kind, "All types")
    if (selected_kind != "All types") files <- files[kind == selected_kind, , drop = FALSE]
    sample <- value_or(input$rna_file_sample, "all")
    if (!identical(sample, "all") && sample %in% rna_files_for_tool()$Sample) files <- files[files$Sample == sample, , drop = FALSE]
    files
  })
  rna_files_display <- reactive({
    files <- rna_files_filtered()
    display <- files[, c("Tool", "Sample", "File", "Size", "Modified"), drop = FALSE]
    display$Download <- vapply(files[["Absolute path"]], function(path) sprintf(
      "<button type=\"button\" class=\"btn btn-primary btn-xs download-result-file\" data-path=\"%s\">Download</button>",
      htmltools::htmlEscape(path, attribute = TRUE)
    ), character(1))
    display$Delete <- vapply(files[["Absolute path"]], function(path) sprintf(
      "<button type=\"button\" class=\"btn btn-danger btn-xs delete-result-file\" data-path=\"%s\">Delete</button>",
      htmltools::htmlEscape(path, attribute = TRUE)
    ), character(1))
    display$Actions <- if (nrow(files)) sprintf(
      '<details class="rna-file-actions"><summary aria-label="Actions for %s">Actions</summary>%s %s %s</details>',
      htmltools::htmlEscape(files$File, attribute = TRUE), files[["Copy path"]], display$Download, display$Delete
    ) else character()
    display$Download <- display$Delete <- NULL
    display$Bytes <- files$Bytes
    display
  })
  if (DT_AVAILABLE) {
    output$rna_files_table <- DT::renderDT(DT::datatable(
      rna_files_display(),
      rownames = FALSE,
      escape = c("Tool", "Sample", "File", "Size", "Modified"),
      options = list(
        pageLength = 25,
        scrollX = TRUE,
        scrollCollapse = TRUE,
        autoWidth = FALSE,
        order = list(list(4, "desc")),
        columnDefs = list(list(targets = 3, orderData = 6),
                          list(targets = 5, orderable = FALSE, searchable = FALSE),
                          list(targets = 6, visible = FALSE, searchable = FALSE))
      ),
      callback = DT::JS(
        "table.on('click', 'button.copy-result-path', function(){",
        "  var button = this;",
        "  var path = button.getAttribute('data-path') || '';",
        "  var done = function(){ var old = button.textContent; button.textContent = 'Copied'; setTimeout(function(){ button.textContent = old; }, 1200); };",
        "  if (navigator.clipboard && window.isSecureContext) { navigator.clipboard.writeText(path).then(done); }",
        "  else { var box = document.createElement('textarea'); box.value = path; document.body.appendChild(box); box.select(); document.execCommand('copy'); document.body.removeChild(box); done(); }",
        "});",
        "table.on('click', 'button.download-result-file', function(){ Shiny.setInputValue('rna_download_file_request', {path: this.getAttribute('data-path') || '', nonce: Date.now()}, {priority: 'event'}); });",
        "table.on('click', 'button.delete-result-file', function(){ Shiny.setInputValue('rna_delete_file_request', {path: this.getAttribute('data-path') || '', nonce: Date.now()}, {priority: 'event'}); });"
      )
    ))
  } else {
    output$rna_files_table <- renderTable(rna_files_filtered()[c("Tool", "Sample", "File", "Size", "Modified")])
  }
  output$download_rna_file_catalog <- downloadHandler(
    filename = function() paste0(project_name, "_file_catalog.csv"),
    content = function(file) write.csv(rna_files_filtered()[, c("Tool", "Sample", "File", "Size", "Modified"), drop = FALSE], file, row.names = FALSE, quote = TRUE)
  )
  observeEvent(input$rna_download_file_request, {
    path <- validated_rna_result_file(input$rna_download_file_request$path)
    if (!nzchar(path)) {
      showNotification("The selected file is unavailable or outside this project.", type = "error")
      return()
    }
    selected_rna_download_path(path)
    session$sendCustomMessage("rna-trigger-file-download", list())
  }, ignoreInit = TRUE)
  output$download_selected_rna_file <- downloadHandler(
    filename = function() {
      path <- validated_rna_result_file(selected_rna_download_path())
      if (nzchar(path)) basename(path) else "result_file"
    },
    content = function(file) {
      path <- validated_rna_result_file(selected_rna_download_path())
      req(nzchar(path))
      if (!file.copy(path, file, overwrite = TRUE)) stop("Could not copy the selected result file for download.")
    },
    contentType = "application/octet-stream"
  )
  observeEvent(input$rna_delete_file_request, {
    path <- validated_rna_result_file(input$rna_delete_file_request$path)
    if (!nzchar(path)) {
      showNotification("The selected file is unavailable or outside this project.", type = "error")
      return()
    }
    pending_rna_delete_path(path)
    showModal(modalDialog(
      title = "Delete this result file?",
      tags$p("This permanently deletes one file from the selected RNA-seq project."),
      tags$ul(tags$li(tags$strong("File: "), basename(path)), tags$li(tags$strong("Absolute path: "), tags$code(path))),
      tags$p(tags$strong("This cannot be undone.")),
      footer = tagList(modalButton("Cancel"), actionButton("confirm_delete_rna_file", "Delete file", class = "btn-danger")),
      easyClose = TRUE
    ))
  }, ignoreInit = TRUE)
  observeEvent(input$confirm_delete_rna_file, {
    path <- validated_rna_result_file(pending_rna_delete_path())
    removeModal()
    pending_rna_delete_path("")
    if (!nzchar(path)) {
      showNotification("The file is no longer available or is outside this project.", type = "error")
      return()
    }
    if (!file.remove(path)) {
      showNotification(paste("Could not delete", basename(path)), type = "error")
      return()
    }
    rna_result_files_state(rna_result_file_catalog(sample_ids = samples))
    showNotification(paste("Deleted", basename(path)), type = "message")
  }, ignoreInit = TRUE)

  get_gtf_map <- function(species) {
    if (identical(species, "mouse")) {
      if (is.null(gtf_cache$mouse)) gtf_cache$mouse <- read_gtf_gene_map(mouse_gtf_path)
      return(gtf_cache$mouse)
    }
    if (identical(species, "human")) {
      if (is.null(gtf_cache$human)) gtf_cache$human <- read_gtf_gene_map(human_gtf_path)
      return(gtf_cache$human)
    }
    if (identical(species, "maize")) {
      if (is.null(gtf_cache$maize)) gtf_cache$maize <- read_gtf_gene_map(maize_gtf_path)
      return(gtf_cache$maize)
    }
    NULL
  }

  save_normalized_counts_gene_names <- function(treatment_value, control_value) {
    base_path <- normalized_counts_path(treatment_value, control_value, "gene_id")
    out_path <- normalized_counts_gene_name_path(treatment_value, control_value)
    if (file.exists(out_path)) {
      return(list(ok = TRUE, message = sprintf("Using saved gene-name normalized counts: %s", out_path), path = out_path))
    }
    df <- read_normalized_counts(base_path)
    if (is.null(df) || !"gene_label" %in% colnames(df) || !nrow(df)) {
      return(list(ok = FALSE, message = "Normalized-counts file was not found or was empty.", path = NA_character_))
    }
    if (!looks_like_gene_id(df$gene_label)) {
      return(list(ok = TRUE, message = "DESeq2 normalized-count labels already look like gene names.", path = base_path))
    }
    species <- detect_species_from_ids(df$gene_label)
    map_df <- get_gtf_map(species)
    conv <- convert_gene_labels(df$gene_label, map_df)
    mapped <- sum(!is.na(conv$values) & nzchar(conv$values) & conv$values != df$gene_label)
    if (mapped == 0) {
      return(list(ok = FALSE, message = sprintf("No DESeq2 normalized-count gene IDs were mapped using the %s GTF.", value_or(species, "detected")), path = NA_character_))
    }
    df$gene_label <- conv$values
    df <- aggregate_display_matrix(df, "gene_label")
    colnames(df)[colnames(df) == "gene_label"] <- "gene_name"
    dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
    write.table(df, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    list(ok = TRUE, message = sprintf("Saved duplicate-combined DESeq2 gene-name normalized counts (%s IDs mapped) to %s.", mapped, out_path), path = out_path)
  }

  save_deg_gene_names <- function(treatment_value, control_value) {
    base_path <- deg_table_path(treatment_value, control_value, "gene_id")
    out_path <- deg_table_path(treatment_value, control_value, "gene_name")
    if (file.exists(out_path)) {
      return(list(ok = TRUE, message = sprintf("Using saved gene-name DEG table: %s", out_path), path = out_path))
    }
    df <- read_deg_table(base_path)
    if (is.null(df) || !"gene_label" %in% colnames(df) || !nrow(df)) {
      return(list(ok = FALSE, message = "DEG table was not found or was empty.", path = NA_character_))
    }
    if (!looks_like_gene_id(df$gene_label)) {
      dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
      out <- df[, setdiff(colnames(df), "gene_label"), drop = FALSE]
      rownames(out) <- make.unique(as.character(df$gene_label))
      write.table(out, out_path, sep = "\t", quote = FALSE, row.names = TRUE)
      return(list(ok = TRUE, message = sprintf("DEG labels already look like gene names; saved copy to %s.", out_path), path = out_path))
    }
    species <- detect_species_from_ids(df$gene_label)
    map_df <- get_gtf_map(species)
    conv <- convert_gene_labels(df$gene_label, map_df)
    mapped <- sum(!is.na(conv$values) & nzchar(conv$values) & conv$values != df$gene_label)
    if (mapped == 0) {
      return(list(ok = FALSE, message = sprintf("No DEG gene IDs were mapped using the %s GTF.", value_or(species, "detected")), path = NA_character_))
    }
    out <- df[, setdiff(colnames(df), "gene_label"), drop = FALSE]
    out$original_gene_id <- df$gene_label
    out <- out[, c("original_gene_id", setdiff(colnames(out), "original_gene_id")), drop = FALSE]
    rownames(out) <- make.unique(as.character(conv$values))
    dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
    write.table(out, out_path, sep = "\t", quote = FALSE, row.names = TRUE)
    list(ok = TRUE, message = sprintf("Saved gene-name DEG table (%s IDs mapped) to %s.", mapped, out_path), path = out_path)
  }

  aggregated_gene_name_matrix_path <- function(path) {
    sub("(\\.txt|\\.tsv)$", "_aggregated.txt", gene_name_matrix_path(path))
  }

  selected_deseq_file <- function(treatment, control, label_mode, kind) {
    result_stamp("deseq")
    is_counts <- identical(kind, "normalized_counts")
    path_for <- if (is_counts) normalized_counts_path else deg_table_path
    base <- path_for(treatment, control, "gene_id")
    if (!identical(label_mode, "gene_name")) return(base)
    named <- path_for(treatment, control, "gene_name")
    if (file.exists(named)) return(named)
    source_mode <- if (is_counts) normalized_counts_raw_label_mode else deg_table_raw_label_mode
    if (identical(source_mode(treatment, control), "gene_name")) return(base)
    convert <- if (is_counts) save_normalized_counts_gene_names else save_deg_gene_names
    converted <- convert(treatment, control)
    if (isTRUE(converted$ok) && file.exists(converted$path)) converted$path else base
  }

  save_gene_name_matrix <- function(path, mode = c("rsem", "kallisto", "featurecounts", "deseq")) {
    mode <- match.arg(mode)
    df <- read_saved_count_matrix(path)
    if (is.null(df) || !nrow(df)) {
      return(list(ok = FALSE, message = "Matrix file was not found or was empty.", path = NA_character_))
    }
    if (grepl("_gene_name\\.txt$", basename(path))) {
      return(list(ok = TRUE, message = "This matrix is already the gene-name version.", path = path))
    }
    out_file <- gene_name_matrix_path(path)
    if (identical(mode, "kallisto")) {
      id_col <- intersect(c("target_id", "transcript_id", "gene_id"), colnames(df))[1]
      if (is.na(id_col)) id_col <- colnames(df)[1]
      meta <- parse_kallisto_target_metadata(df[[id_col]])
      if ("gene_symbol" %in% colnames(df)) meta$gene_name <- df$gene_symbol
      if ("gene_name" %in% colnames(df)) meta$gene_name <- df$gene_name
      if ("gene_id" %in% colnames(df)) meta$gene_id <- df$gene_id
      if ("transcript_id" %in% colnames(df)) meta$transcript_id <- df$transcript_id
      if ("transcript_name" %in% colnames(df)) meta$transcript_name <- df$transcript_name
      if ("biotype" %in% colnames(df)) meta$biotype <- df$biotype
      if (!any(!is.na(meta$gene_name) & nzchar(meta$gene_name)) && any(!is.na(meta$gene_id) & nzchar(meta$gene_id))) {
        species <- detect_species_from_ids(meta$gene_id)
        map_df <- get_gtf_map(species)
        conv <- convert_gene_labels(meta$gene_id, map_df)
        meta$gene_name <- conv$values
      }
      sample_cols <- setdiff(colnames(df), c(id_col, "target_id", "transcript_id", "gene_id", "gene_name", "gene_symbol", "transcript_name", "biotype"))
      keep_meta <- c("gene_name", "transcript_id", "gene_id", "transcript_name", "biotype")
      out <- cbind(meta[, keep_meta, drop = FALSE], df[, sample_cols, drop = FALSE])
      mapped <- sum(!is.na(out$gene_name) & nzchar(out$gene_name) & out$gene_name != out$gene_id, na.rm = TRUE)
      write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
      return(list(ok = TRUE, message = sprintf("Saved Kallisto gene-name matrix (%s rows with gene names) to %s.", mapped, out_file), path = out_file))
    }

    gene_col <- intersect(c("gene_id", "Geneid"), colnames(df))[1]
    if (is.na(gene_col)) gene_col <- colnames(df)[1]
    ids <- as.character(df[[gene_col]])
    species <- detect_species_from_ids(ids)
    map_df <- get_gtf_map(species)
    conv <- convert_gene_labels(ids, map_df)
    mapped <- sum(!is.na(conv$values) & nzchar(conv$values) & conv$values != ids)
    if (mapped == 0) {
      return(list(ok = FALSE, message = "No Ensembl gene IDs were mapped to gene names from the local GTF.", path = NA_character_))
    }
    if ("transcript_id" %in% colnames(df)) {
      df$gene_name <- conv$values
      out <- df[, c("transcript_id", "gene_name", setdiff(colnames(df), c("transcript_id", "gene_name", gene_col))), drop = FALSE]
    } else {
      df[[gene_col]] <- conv$values
      colnames(df)[match(gene_col, colnames(df))] <- "gene_name"
      out <- df
    }
    write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    label <- switch(mode, rsem = "RSEM", kallisto = "Kallisto", featurecounts = "featureCounts", deseq = "DESeq2")
    list(ok = TRUE, message = sprintf("Saved %s gene-name matrix (%s IDs mapped) to %s.", label, mapped, out_file), path = out_file)
  }

  qc_samples <- reactive({
    if (length(design_samples)) return(design_samples)
    reports <- result_stamp("fastqc")
    trimmed <- result_stamp("cutadapt")
    req(!is.null(reports), !is.null(trimmed))
    report_stems <- sub("_(fastqc|screen)\\.html$", "", basename(reports$path[reports$size > 0]))
    read_stems <- sub(fastq_suffix, "", basename(trimmed), ignore.case = TRUE)
    union(samples, qc_sample_names(c(report_stems, read_stems)))
  })
  observe({
    if (length(design_samples)) return()
    ids <- qc_samples()
    updateSelectInput(session, "sample", choices = ids, selected = keep_choice("sample", ids))
  })
  qc_reports <- reactive({
    req(input$sample, input$sample %in% qc_samples())
    snapshot <- result_stamp("fastqc")
    req(!is.null(snapshot))
    paths <- snapshot$path[snapshot$size > 0]
    for_mode <- function(trimmed) list(
      r1 = qc_file_map(input$sample, "R1", trimmed, paths),
      r2 = qc_file_map(input$sample, "R2", trimmed, paths))
    list(raw = for_mode(FALSE), trimmed = for_mode(TRUE))
  })
  trimmed_reads_ready <- reactive({
    req(input$sample, input$sample %in% qc_samples())
    snapshot <- result_stamp("cutadapt")
    req(!is.null(snapshot))
    cutadapt_reads_available(input$sample, snapshot)
  })
  # The browser sends qc_mode_choice only for a person's checkbox change.
  # The automatic check and Shiny's initial input binding leave this map alone.
  qc_choices <- reactiveValues()
  observeEvent(input$qc_mode_choice, {
    choice <- input$qc_mode_choice
    if (!identical(choice$project, qc_project_key) || !identical(choice$sample, input$sample) ||
        !choice$sample %in% qc_samples() || !is.logical(choice$trimmed) || length(choice$trimmed) != 1L) return()
    qc_choices[[choice$sample]] <- isTRUE(choice$trimmed)
  }, ignoreInit = TRUE)
  qc_trimmed <- reactive({
    req(input$sample, input$sample %in% qc_samples())
    manual <- qc_choices[[input$sample]]
    if (!is.null(manual)) return(manual)
    trimmed_reads_ready() || length(unlist(qc_reports()$trimmed)) > 0L
  })
  observe({
    updateCheckboxInput(session, "show_trimmed", value = qc_trimmed())
  })
  qc_mode_label <- reactive(if (qc_trimmed()) "trimmed" else "untrimmed")
  current_files <- reactive(if (qc_trimmed()) qc_reports()$trimmed else qc_reports()$raw)
  qc_mode_available <- reactive(length(unlist(current_files())) > 0L)
  output$qc_status_ui <- renderUI({
    if (is.null(input$sample) || !nzchar(input$sample)) {
      return(status_box("No sample names are available yet for QC display.", "warning"))
    }
    if (qc_trimmed() && !qc_mode_available() && trimmed_reads_ready()) {
      return(status_box(sprintf("Cutadapt-trimmed reads are available for %s. Run FastQC on the trimmed reads to see the reports.", input$sample)))
    }
    if (!NROW(result_stamp("fastqc"))) {
      return(status_box("FastQC has not been run yet.", "warning"))
    }
    if (!qc_mode_available()) {
      return(status_box(sprintf("QC has not been run on %s reads.", qc_mode_label()), "warning"))
    }
    NULL
  })

  output$r1_fastqc_ui <- renderUI({
    if (is.null(current_files())) return(tags$p("No sample selected."))
    if (!qc_mode_available()) return(tags$p(sprintf("QC has not been run on %s reads.", qc_mode_label())))
    iframe_or_message(current_files()$r1$fastqc, missing_message = sprintf("FastQC has not been generated yet for %s R1 (%s reads).", input$sample, qc_mode_label()))
  })

  output$r1_screen_ui <- renderUI({
    if (is.null(current_files())) return(tags$p("No sample selected."))
    if (!qc_mode_available()) return(tags$p(sprintf("QC has not been run on %s reads.", qc_mode_label())))
    iframe_or_message(current_files()$r1$screen, missing_message = sprintf("FastQ Screen has not been generated yet for %s R1 (%s reads).", input$sample, qc_mode_label()))
  })

  output$r2_fastqc_ui <- renderUI({
    if (is.null(current_files())) return(tags$p("No sample selected."))
    if (!qc_mode_available()) return(tags$p(sprintf("QC has not been run on %s reads.", qc_mode_label())))
    iframe_or_message(current_files()$r2$fastqc, missing_message = sprintf("FastQC has not been generated yet for %s R2 (%s reads).", input$sample, qc_mode_label()))
  })

  output$r2_screen_ui <- renderUI({
    if (is.null(current_files())) return(tags$p("No sample selected."))
    if (!qc_mode_available()) return(tags$p(sprintf("QC has not been run on %s reads.", qc_mode_label())))
    iframe_or_message(current_files()$r2$screen, missing_message = sprintf("FastQ Screen has not been generated yet for %s R2 (%s reads).", input$sample, qc_mode_label()))
  })

  star_qc <- reactive({
    result_stamp("star")
    read_star_qc(file.path(data_dir, "star"), star_summary_path)
  })
  observe({
    choices <- setdiff(names(star_qc()), "metric")
    choices <- union(intersect(samples, choices), choices)
    selected <- isolate(input$star_sample)
    if (!length(selected) || !selected %in% choices) selected <- utils::head(choices, 1L)
    updateSelectInput(session, "star_sample", choices = choices, selected = selected)
  })

  output$star_status_ui <- renderUI({
    if (!NROW(star_qc())) {
      return(status_box("STAR alignment summary has not been generated yet.", "warning"))
    }
    NULL
  })

  star_summary_table_df <- reactive({
    summary <- star_qc()
    req(NROW(summary) > 0L)
    order_sample_columns(summary, annotation_col = value_or(input$star_sample_sort_col, "__alpha__"), design_df = design_df, id_cols = c("metric"))
  })

  star_sample_table_df <- reactive({
    summary <- star_qc()
    req(NROW(summary) > 0L, input$star_sample)
    sample_col <- input$star_sample
    req(sample_col %in% names(summary))
    data.frame(
      Metric = summary$metric,
      Value = summary[[sample_col]],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })

  if (DT_AVAILABLE) {
    output$star_summary_table <- DT::renderDT({
      df <- star_summary_table_df()
      simple_dt(df, page_length = 50)
    }, server = FALSE)
  } else {
    output$star_summary_table <- renderTable({
      df <- star_summary_table_df()
      rownames(df) <- df$metric
      df$metric <- NULL
      format_numeric_commas(df)
    }, rownames = TRUE, striped = TRUE, bordered = TRUE, spacing = "s")
  }

  output$star_sample_table <- renderTable({
    format_numeric_commas(star_sample_table_df())
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$download_star_summary <- downloadHandler(
    filename = function() download_filename("qc_star_summary"),
    content = function(file) write_csv_download(safe_download_df(star_summary_table_df()), file)
  )
  output$download_star_sample <- downloadHandler(
    filename = function() download_filename(paste0("qc_star_", value_or(input$star_sample, "sample"))),
    content = function(file) write_csv_download(safe_download_df(star_sample_table_df()), file)
  )

  raw_count_matrix <- reactive({
    result_stamp("counts")
    read_featurecounts_table(featurecounts_dir, count_matrix_path)
  })
  nonzero_counts <- reactive(nonzero_count_rows(raw_count_matrix()))
  counts_qc <- reactive({
    result_stamp("counts")
    read_featurecounts_qc(featurecounts_dir, featurecounts_summary_path, raw_count_matrix())
  })
  observe({
    cols <- setdiff(names(counts_qc()), "Status")
    choices <- union(intersect(samples, cols), cols)
    updateSelectInput(session, "featurecounts_qc_sample", choices = choices,
                      selected = keep_choice("featurecounts_qc_sample", choices, utils::head(choices, 1L)))
  })
  output$featurecounts_qc_status_ui <- renderUI({
    if (!NROW(counts_qc())) return(status_box("FeatureCounts summary has not been generated yet.", "warning"))
    NULL
  })

  featurecounts_summary_table_df <- reactive({
    qc <- counts_qc()
    req(NROW(qc) > 0L)
    order_sample_columns(qc, annotation_col = value_or(input$featurecounts_qc_sample_sort_col, "__alpha__"),
                         design_df = design_df, id_cols = "Status")
  })

  featurecounts_sample_table_df <- reactive({
    qc <- counts_qc()
    sample_col <- input$featurecounts_qc_sample
    req(NROW(qc) > 0L, sample_col, sample_col %in% names(qc))
    data.frame(Status = qc$Status, Value = qc[[sample_col]], check.names = FALSE, stringsAsFactors = FALSE)
  })

  if (DT_AVAILABLE) {
    output$featurecounts_summary_table <- DT::renderDT({
      df <- featurecounts_summary_table_df()
      simple_dt(df, page_length = 50)
    }, server = FALSE)
  } else {
    output$featurecounts_summary_table <- renderTable({
      df <- featurecounts_summary_table_df()
      rownames(df) <- df$Status
      df$Status <- NULL
      format_numeric_commas(df)
    }, rownames = TRUE, striped = TRUE, bordered = TRUE, spacing = "s")
  }

  output$featurecounts_sample_table <- renderTable({
    format_numeric_commas(featurecounts_sample_table_df())
  }, striped = TRUE, bordered = TRUE, spacing = "s")

  output$download_featurecounts_summary <- downloadHandler(
    filename = function() download_filename("qc_featurecounts_summary"),
    content = function(file) write_csv_download(safe_download_df(featurecounts_summary_table_df()), file)
  )
  output$download_featurecounts_sample <- downloadHandler(
    filename = function() download_filename(paste0("qc_featurecounts_", value_or(input$featurecounts_qc_sample, "sample"))),
    content = function(file) write_csv_download(safe_download_df(featurecounts_sample_table_df()), file)
  )

  featurecounts_raw_label_mode <- function() {
    if (!NROW(raw_count_matrix()) || !"Geneid" %in% colnames(nonzero_counts())) return("gene_id")
    if (looks_like_gene_id(nonzero_counts()$Geneid)) "gene_id" else "gene_name"
  }

  output$featurecounts_label_mode_ui <- renderUI({
    raw_mode <- featurecounts_raw_label_mode()
    choices <- if (identical(configured_species, "maize")) {
      c("Gene ID" = "gene_id")
    } else if (identical(raw_mode, "gene_name")) {
      c("Gene name" = "gene_name")
    } else {
      c("Gene ID" = "gene_id", "Gene name" = "gene_name")
    }
    selected <- value_or(input$featurecounts_label_mode, raw_mode)
    if (!selected %in% unname(choices)) selected <- raw_mode
    selectInput("featurecounts_label_mode", "Gene label", choices = choices, selected = selected, selectize = FALSE)
  })

  featurecounts_named_df <- reactive({
    raw <- nonzero_counts()
    if (!NROW(raw)) return(NULL)
    path <- aggregated_gene_name_matrix_path(count_matrix_path)
    converted_path <- gene_name_matrix_path(count_matrix_path)
    stamp <- result_stamp("counts")
    inputs <- if (NROW(stamp)) stamp[!grepl("\\.summary$", stamp$path) & stamp$path != featurecounts_summary_path, ] else NULL
    newest <- if (NROW(inputs)) max(inputs$modified) else as.numeric(file.mtime(count_matrix_path))
    expected <- setdiff(names(raw), "Geneid")
    for (candidate in c(path, converted_path)) {
      if (!file.exists(candidate) || !is.finite(newest) || as.numeric(file.mtime(candidate)) < newest) next
      saved <- read_saved_count_matrix(candidate)
      if ("gene_name" %in% names(saved) && setequal(setdiff(names(saved), "gene_name"), expected)) {
        names(saved)[match("gene_name", names(saved))] <- "Geneid"
        if (identical(candidate, converted_path)) saved <- aggregate_display_matrix(saved, "Geneid")
        return(saved)
      }
    }
    if (identical(featurecounts_raw_label_mode(), "gene_id")) {
      ids <- raw$Geneid
      mapped <- convert_gene_labels(ids, get_gtf_map(detect_species_from_ids(ids)))$values
      if (!any(mapped != ids, na.rm = TRUE)) return(NULL)
      raw$Geneid <- mapped
    }
    named <- aggregate_display_matrix(raw, "Geneid")
    # Preserve the saved gene-name matrix for native projects once the
    # aggregate exists. While samples finish, the current display is in memory.
    if (file.exists(count_matrix_path) && !nzchar(plot_export_dir)) {
      saved <- named
      names(saved)[1L] <- "gene_name"
      tmp <- tempfile("named-counts-", tmpdir = dirname(path))
      on.exit(unlink(tmp), add = TRUE)
      tryCatch({
        write.table(saved, tmp, sep = "\t", quote = FALSE, row.names = FALSE)
        file.rename(tmp, path)
      }, error = function(e) FALSE)
    }
    named
  })

  output$featurecounts_convert_ui <- renderUI({
    if (!NROW(raw_count_matrix()) || !identical(input$featurecounts_label_mode, "gene_name")) return(NULL)
    if (identical(featurecounts_raw_label_mode(), "gene_name")) {
      tags$span(class = "tiny-note", "featureCounts was run with gene_name; using gene names directly.")
    }
  })

  featurecounts_display_df <- reactive({
    if (identical(value_or(input$featurecounts_label_mode, "gene_id"), "gene_name")) {
      named <- featurecounts_named_df()
      if (!is.null(named)) return(named)
    }
    nonzero_counts()
  })

  output$featurecounts_status_ui <- renderUI({
    if (!NROW(raw_count_matrix())) return(status_box("Raw count matrix has not been generated yet.", "warning"))
    if (identical(input$featurecounts_label_mode, "gene_name") && is.null(featurecounts_named_df())) {
      return(status_box("Gene names could not be mapped. Showing the original identifiers.", "warning"))
    }
    NULL
  })

  observe({
    req(identical(input$main_tabs, "Counts"))
    req(identical(input$counts_subtab, "Raw Counts"))
    if (!NROW(raw_count_matrix())) {
      updateSelectizeInput(session, "gene_query", choices = character(0), selected = character(0), server = TRUE)
      return()
    }
    df <- featurecounts_display_df()
    updateSelectizeInput(
      session,
      "gene_query",
      choices = df$Geneid,
      selected = keep_choice("gene_query", df$Geneid, character(0)),
      server = TRUE
    )
  })

  raw_counts_table_df <- reactive({
    req(NROW(raw_count_matrix()) > 0L)
    display_df <- featurecounts_display_df()
    q <- input$gene_query
    if (is.null(q) || !nzchar(trimws(q))) {
      show_df <- display_df
    } else {
      idx <- tolower(display_df$Geneid) == tolower(trimws(q))
      hits <- display_df[idx, , drop = FALSE]
      show_df <- hits
    }
    sort_df_by_col(show_df, "Geneid", "asc")
  })

  if (DT_AVAILABLE) {
    output$gene_search_table <- DT::renderDT({
      df <- raw_counts_table_df()
      simple_dt(df, page_length = 25)
    }, server = TRUE)
  } else {
    output$gene_search_table <- renderTable({
      df <- raw_counts_table_df()
      rownames(df) <- make.unique(as.character(df$Geneid))
      df$Geneid <- NULL
      format_numeric_commas(df)
    }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = TRUE)
  }

  library_totals <- reactive({
    req(NROW(raw_count_matrix()) > 0L)
    counts <- raw_count_matrix()
    cols <- setdiff(names(counts), "Geneid")
    cols <- union(intersect(samples, cols), cols)
    values <- counts[cols]
    data.frame(Sample = cols,
               `Total counts` = vapply(values, sum, numeric(1)),
               `Detected features` = vapply(values, function(x) sum(x > 0), numeric(1)),
               check.names = FALSE, row.names = NULL)
  })
  output$download_rna_library_totals <- downloadHandler(
    filename = function() download_filename("sample_totals"),
    content = function(file) write_csv_download(library_totals(), file)
  )
  if (DT_AVAILABLE) {
    output$rna_library_table <- DT::renderDT({
      totals <- library_totals()
      widget <- simple_dt(totals, page_length = 25)
      if (!nrow(totals) || max(totals[["Total counts"]]) <= 0) return(widget)
      DT::formatStyle(widget, "Total counts",
                      backgroundImage = DT::styleColorBar(c(0, totals[["Total counts"]]), "#d8eae8"),
                      backgroundSize = "95% 55%", backgroundRepeat = "no-repeat", backgroundPosition = "center")
    })
  } else {
    output$rna_library_table <- renderTable(format_numeric_commas(library_totals()))
  }
  output$download_raw_counts_table <- downloadHandler(
    filename = function() download_filename("counts_raw_featurecounts"),
    content = function(file) write_csv_download(safe_download_df(raw_counts_table_df()), file)
  )

  if (optional_quantifiers_enabled) {
    rsem_label_status <- reactiveVal(NULL)
    rsem_conversion_status <- reactiveVal(NULL)
    rsem_loaded <- reactiveVal(FALSE)

    observeEvent(input$rsem_load_matrix, {
      rsem_loaded(TRUE)
      rsem_label_status(NULL)
    }, ignoreInit = TRUE)

    observeEvent(list(input$rsem_type, input$rsem_metric, input$rsem_label_mode), {
      rsem_loaded(FALSE)
      rsem_label_status(NULL)
      rsem_conversion_status(NULL)
      updateSelectizeInput(session, "rsem_query", choices = character(0), selected = character(0), server = TRUE)
    }, ignoreInit = TRUE)

    output$rsem_convert_ui <- renderUI({
      result_stamp("rsem")
      req(input$rsem_type, input$rsem_metric)
      base_path <- rsem_saved_matrix_path(input$rsem_type, input$rsem_metric, "gene_id")
      converted_path <- gene_name_matrix_path(base_path)
      if (!file.exists(base_path) && !file.exists(converted_path)) {
        return(tags$span(class = "tiny-note", "Saved RSEM matrix not found yet. Run the RSEM step first."))
      }
      if (identical(value_or(input$rsem_label_mode, "gene_id"), "gene_name")) {
        if (file.exists(converted_path) && (!file.exists(base_path) || file.mtime(converted_path) >= file.mtime(base_path))) {
          return(tags$span(class = "tiny-note", "Using saved RSEM gene-name matrix."))
        }
      }
      NULL
    })

    get_rsem_matrix <- reactive({
      result_stamp("rsem")
      req(input$rsem_type, input$rsem_metric)
      label_mode <- value_or(input$rsem_label_mode, "gene_id")
      if (identical(label_mode, "gene_name")) {
        base_path <- rsem_saved_matrix_path(input$rsem_type, input$rsem_metric, "gene_id")
        converted_path <- gene_name_matrix_path(base_path)
        if (file.exists(base_path) && (!file.exists(converted_path) || file.mtime(converted_path) < file.mtime(base_path))) {
          res <- save_gene_name_matrix(base_path, "rsem")
          rsem_conversion_status(res$message)
          if (!isTRUE(res$ok)) return(read_saved_count_matrix(base_path))
        }
      }
      matrix_path <- rsem_saved_matrix_path(input$rsem_type, input$rsem_metric, label_mode)
      read_saved_count_matrix(matrix_path)
    })

    rsem_display_df <- reactive({
      req(isTRUE(rsem_loaded()))
      raw_df <- get_rsem_matrix()
      req(!is.null(raw_df))
      label_mode <- value_or(input$rsem_label_mode, "gene_id")
      matrix_path <- rsem_saved_matrix_path(input$rsem_type, input$rsem_metric, label_mode)
      df <- raw_df
      status_message <- rsem_conversion_status()
      if (is.null(status_message) || !nzchar(status_message)) {
        status_message <- sprintf("Using saved RSEM matrix: %s", matrix_path)
      }
      if (!"gene_name" %in% colnames(df) && "gene_id" %in% colnames(df)) {
        original_gene_id <- as.character(df$gene_id)
        if (identical(label_mode, "gene_name")) {
          if (looks_like_gene_id(original_gene_id)) {
            species <- detect_species_from_ids(original_gene_id)
            map_df <- get_gtf_map(species)
            conv <- convert_gene_labels(original_gene_id, map_df)
            df$gene_name <- conv$values
            mapped_all <- sum(!is.na(df$gene_name) & nzchar(df$gene_name) & df$gene_name != original_gene_id)
            status_message <- if (mapped_all > 0) {
              sprintf("RSEM display is showing gene names using %s GTF (%s IDs mapped).", value_or(species, "detected"), mapped_all)
            } else {
              sprintf("RSEM gene-name display requested, but no IDs were mapped using the %s GTF.", value_or(species, "detected"))
            }
          } else {
            df$gene_name <- original_gene_id
            status_message <- "RSEM gene labels already look like gene names."
          }
        }
      }

      if (identical(label_mode, "gene_name") && "gene_name" %in% colnames(df)) {
        if (identical(input$rsem_type, "genes")) {
          df <- df[, c("gene_name", setdiff(colnames(df), c("gene_name", "gene_id"))), drop = FALSE]
        } else {
          df <- df[, c("transcript_id", "gene_name", setdiff(colnames(df), c("transcript_id", "gene_name", "gene_id"))), drop = FALSE]
        }
      } else if (identical(input$rsem_type, "genes") && "gene_id" %in% colnames(df)) {
        df <- df[, c("gene_id", setdiff(colnames(df), c("gene_id", "gene_name"))), drop = FALSE]
      } else {
        df <- df[, c(intersect(c("transcript_id", "gene_id"), colnames(df)), setdiff(colnames(df), c("transcript_id", "gene_id", "gene_name"))), drop = FALSE]
      }

      rsem_label_status(status_message)
      df
    })

    output$rsem_status_ui <- renderUI({
      if (!NROW(result_stamp("rsem"))) return(status_box("RSEM results have not been generated yet.", "warning"))
      if (!isTRUE(rsem_loaded())) {
        return(status_box("Choose RSEM settings, then click 'Load RSEM matrix' to render the table.", "info"))
      }
      if (is.null(get_rsem_matrix())) {
        return(status_box("Saved RSEM matrix has not been generated yet. Run the RSEM step to build it in the counts folder.", "warning"))
      }
      rsem_display_df()
      msg <- rsem_label_status()
      if (is.null(msg) || !nzchar(msg)) return(NULL)
      tags$div(
        style = "margin-bottom: 12px; padding: 10px 12px; background: #eef5ff; border: 1px solid #b9d0f5; border-radius: 6px;",
        msg
      )
    })

    observe({
      req(identical(input$main_tabs, "Counts"))
      req(identical(input$counts_subtab, "RSEM"))
      req(input$rsem_type, input$rsem_metric)
      req(isTRUE(rsem_loaded()))
      df <- rsem_display_df()
      req(!is.null(df))
      id_col <- if (identical(input$rsem_type, "genes")) colnames(df)[1] else if (identical(value_or(input$rsem_label_mode, "gene_id"), "gene_name") && "gene_name" %in% colnames(df)) "gene_name" else "transcript_id"
      vals <- sort(unique(df[[id_col]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      updateSelectizeInput(
        session,
        "rsem_query",
        choices = vals,
        selected = character(0),
        server = TRUE
      )
      updateSelectInput(
        session,
        "rsem_sort_col",
        choices = colnames(df),
        selected = if (id_col %in% colnames(df)) id_col else colnames(df)[1]
      )
    })

    rsem_table_df <- reactive({
      df <- rsem_display_df()
      req(!is.null(df))
      id_col <- if (identical(input$rsem_type, "genes")) colnames(df)[1] else if (identical(value_or(input$rsem_label_mode, "gene_id"), "gene_name") && "gene_name" %in% colnames(df)) "gene_name" else "transcript_id"
      q <- input$rsem_query
      if (is.null(q) || !nzchar(trimws(q))) {
        show_df <- df
      } else {
        hits <- df[tolower(df[[id_col]]) == tolower(trimws(q)), , drop = FALSE]
        show_df <- if (nrow(hits) == 0) df else hits
      }
      sort_df_by_col(show_df, id_col, "asc")
    })

    if (DT_AVAILABLE) {
      output$rsem_table <- DT::renderDT({
        if (!isTRUE(rsem_loaded())) {
          return(simple_dt(data.frame(Message = "Click 'Load RSEM matrix' to render this table.", stringsAsFactors = FALSE), page_length = 50, scroll_y = "140px"))
        }
        df <- rsem_table_df()
        simple_dt(df, page_length = 50)
      }, server = FALSE)
    } else {
      output$rsem_table <- renderTable({
        if (!isTRUE(rsem_loaded())) return(data.frame(Message = "Click 'Load RSEM matrix' to render this table.", stringsAsFactors = FALSE))
        df <- rsem_table_df()
        id_col <- if (identical(input$rsem_type, "genes")) colnames(df)[1] else if (identical(value_or(input$rsem_label_mode, "gene_id"), "gene_name") && "gene_name" %in% colnames(df)) "gene_name" else "transcript_id"
        rownames(df) <- make.unique(as.character(df[[id_col]]))
        df[[id_col]] <- NULL
        format_numeric_commas(df)
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = TRUE)
    }
    output$download_rsem_table <- downloadHandler(
      filename = function() download_filename(paste0("counts_rsem_", value_or(input$rsem_type, "matrix"), "_", value_or(input$rsem_metric, "metric"), "_", value_or(input$rsem_label_mode, "label"))),
      content = function(file) write_csv_download(safe_download_df(if (isTRUE(rsem_loaded())) rsem_table_df() else NULL), file)
    )
  } else {
    output$rsem_convert_ui <- renderUI(NULL)
    output$rsem_status_ui <- renderUI({
      status_box("RSEM results have not been generated yet.", "warning")
    })
    output$rsem_table <- if (DT_AVAILABLE) DT::renderDT(NULL) else renderTable(NULL)
    output$download_rsem_table <- downloadHandler(
      filename = function() download_filename("counts_rsem_unavailable"),
      content = function(file) write_csv_download(safe_download_df(NULL), file)
    )
  }

  {
    get_deseq_values <- reactive({
      if (is.null(input$deseq_compare_col) || identical(input$deseq_compare_col, "NA") || !nzchar(input$deseq_compare_col)) {
        return(character(0))
      }
      completed_treatments(completed_deseq_catalog(), input$deseq_compare_col)
    })

    output$deseq_treatment_ui <- renderUI({
      vals <- get_deseq_values()
      selectInput("deseq_treatment", "Treatment", choices = vals, selected = keep_choice("deseq_treatment", vals, if (length(vals) > 1) vals[2] else vals), selectize = FALSE)
    })

    output$deseq_control_ui <- renderUI({
      vals <- completed_controls(completed_deseq_catalog(), input$deseq_compare_col, input$deseq_treatment)
      selectInput("deseq_control", "Control", choices = vals, selected = keep_choice("deseq_control", vals), selectize = FALSE)
    })

    output$deseq_label_mode_ui <- renderUI({
      result_stamp("deseq")
      req(input$deseq_treatment, input$deseq_control)
      choices <- normalized_counts_label_choices(input$deseq_treatment, input$deseq_control)
      default_mode <- normalized_counts_raw_label_mode(input$deseq_treatment, input$deseq_control)
      selected <- value_or(input$deseq_label_mode, default_mode)
      if (!selected %in% unname(choices)) selected <- default_mode
      if (!selected %in% unname(choices)) selected <- unname(choices)[1]
      selectInput("deseq_label_mode", "Gene label", choices = choices, selected = selected, selectize = FALSE)
    })

    deseq_effective_label_mode <- reactive({
      result_stamp("deseq")
      req(input$deseq_treatment, input$deseq_control)
      selected <- value_or(input$deseq_label_mode, normalized_counts_raw_label_mode(input$deseq_treatment, input$deseq_control))
      if (identical(selected, "gene_id") && identical(normalized_counts_raw_label_mode(input$deseq_treatment, input$deseq_control), "gene_name")) {
        return("gene_name")
      }
      selected
    })

    deseq_counts_raw_df <- reactive({
      req(input$deseq_compare_col)
      if (identical(input$deseq_compare_col, "NA")) return(NULL)
      req(input$deseq_treatment, input$deseq_control)
      mode <- deseq_effective_label_mode()
      path <- selected_deseq_file(input$deseq_treatment, input$deseq_control, mode, "normalized_counts")
      df <- read_normalized_counts(path)
      if (is.null(df)) return(NULL)
      if ("gene_name" %in% colnames(df) && !"gene_label" %in% colnames(df)) colnames(df)[colnames(df) == "gene_name"] <- "gene_label"
      keep_samples <- design_df$sample[design_df[[input$deseq_compare_col]] %in% c(input$deseq_treatment, input$deseq_control)]
      keep_cols <- c("gene_label", intersect(keep_samples, colnames(df)))
      df[, keep_cols, drop = FALSE]
    })

    output$deseq_convert_ui <- renderUI({
      df <- deseq_counts_raw_df()
      if (is.null(df)) return(NULL)
      if (identical(deseq_effective_label_mode(), "gene_name")) {
        tags$span(class = "tiny-note", "Showing gene-name normalized counts.")
      }
    })

    deseq_counts_df <- reactive({
      df <- deseq_counts_raw_df()
      if (is.null(df)) return(NULL)
      df
    })

    output$deseq_status_ui <- renderUI({
      if (!NROW(completed_deseq_catalog())) {
        return(status_box("DESeq2 normalized counts have not been generated yet.", "warning"))
      }
      if (!nrow(design_df) || !length(comparison_columns)) {
        return(status_box("The design matrix is not available yet, so comparisons cannot be selected.", "warning"))
      }
      req(input$deseq_compare_col)
      if (identical(input$deseq_compare_col, "NA")) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fff7e6; border: 1px solid #f0c36d; border-radius: 6px;",
          "Select a comparison column to view normalized counts."
        ))
      }
      req(input$deseq_treatment, input$deseq_control)
      mode <- deseq_effective_label_mode()
      path <- selected_deseq_file(input$deseq_treatment, input$deseq_control, mode, "normalized_counts")
      if (!file.exists(path)) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fdeeee; border: 1px solid #efb0b0; border-radius: 6px;",
          sprintf("This comparison has not been tested: %s vs %s.", input$deseq_treatment, input$deseq_control)
        ))
      }
      tags$div(
        style = "margin-bottom: 12px; padding: 10px 12px; background: #eef5ff; border: 1px solid #b9d0f5; border-radius: 6px;",
        sprintf(
          "Showing normalized counts for %s vs %s using %s (%s).",
          input$deseq_treatment,
          input$deseq_control,
          input$deseq_compare_col,
          if (identical(deseq_effective_label_mode(), "gene_name")) "gene names" else "gene IDs"
        )
      )
    })

    observe({
      req(identical(input$main_tabs, "Counts"))
      req(identical(input$counts_subtab, "DESeq2 Normalized Counts"))
      df <- deseq_counts_df()
      if (is.null(df)) {
        updateSelectizeInput(session, "deseq_gene_query", choices = character(0), selected = character(0), server = TRUE)
        updateSelectInput(session, "deseq_sort_col", choices = c("gene_label"), selected = "gene_label")
      } else {
        updateSelectizeInput(session, "deseq_gene_query", choices = df$gene_label, selected = intersect(isolate(input$deseq_gene_query), df$gene_label), server = TRUE)
        updateSelectInput(
          session,
          "deseq_sort_col",
          choices = colnames(df),
          selected = if ("gene_label" %in% colnames(df)) "gene_label" else colnames(df)[1]
        )
      }
    })

    deseq_counts_table_df <- reactive({
      df <- deseq_counts_df()
      req(!is.null(df))
      q <- input$deseq_gene_query
      if (is.null(q) || !nzchar(trimws(q))) {
        show_df <- df
      } else {
        hits <- df[tolower(df$gene_label) == tolower(trimws(q)), , drop = FALSE]
        show_df <- if (nrow(hits) == 0) df else hits
      }
      sort_df_by_col(show_df, "gene_label", "asc")
    })

    if (DT_AVAILABLE) {
      output$deseq_counts_table <- DT::renderDT({
        df <- deseq_counts_table_df()
        simple_dt(df, page_length = 25)
      }, server = TRUE)
    } else {
      output$deseq_counts_table <- renderTable({
        show_df <- deseq_counts_table_df()
        rownames(show_df) <- make.unique(as.character(show_df$gene_label))
        show_df$gene_label <- NULL
        format_numeric_commas(show_df)
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = TRUE)
    }
    output$download_deseq_counts_table <- downloadHandler(
      filename = function() download_filename(paste0("counts_deseq2_normalized_", value_or(input$deseq_treatment, "treatment"), "_vs_", value_or(input$deseq_control, "control"))),
      content = function(file) write_csv_download(safe_download_df(deseq_counts_table_df()), file)
    )

    get_deg_values <- reactive({
      if (is.null(input$deg_compare_col) || identical(input$deg_compare_col, "NA") || !nzchar(input$deg_compare_col)) {
        return(character(0))
      }
      completed_treatments(completed_deseq_catalog(), input$deg_compare_col)
    })

    output$deg_treatment_ui <- renderUI({
      vals <- get_deg_values()
      selectInput("deg_treatment", "Treatment", choices = vals, selected = keep_choice("deg_treatment", vals, if (length(vals) > 1) vals[2] else vals), selectize = FALSE)
    })

    output$deg_control_ui <- renderUI({
      vals <- completed_controls(completed_deseq_catalog(), input$deg_compare_col, input$deg_treatment)
      selectInput("deg_control", "Control", choices = vals, selected = keep_choice("deg_control", vals), selectize = FALSE)
    })

    output$deg_label_mode_ui <- renderUI({
      result_stamp("deseq")
      req(input$deg_treatment, input$deg_control)
      choices <- deg_table_label_choices(value_or(input$deg_treatment, ""), value_or(input$deg_control, ""))
      if (!length(choices)) choices <- c("Gene ID" = "gene_id")
      default_mode <- deg_table_raw_label_mode(input$deg_treatment, input$deg_control)
      selected <- value_or(input$deg_label_mode, default_mode)
      if (!selected %in% unname(choices)) selected <- default_mode
      if (!selected %in% unname(choices)) selected <- unname(choices)[1]
      selectInput("deg_label_mode", "DESeq2 result labels", choices = choices, selected = selected, selectize = FALSE)
    })

    deg_effective_label_mode <- reactive({
      result_stamp("deseq")
      req(input$deg_treatment, input$deg_control)
      selected <- value_or(input$deg_label_mode, deg_table_raw_label_mode(input$deg_treatment, input$deg_control))
      if (identical(selected, "gene_id") && identical(deg_table_raw_label_mode(input$deg_treatment, input$deg_control), "gene_name")) {
        return("gene_name")
      }
      selected
    })

    get_plot_values <- reactive({
      if (is.null(input$plot_compare_col) || identical(input$plot_compare_col, "NA") || !nzchar(input$plot_compare_col)) {
        return(character(0))
      }
      completed_treatments(completed_deseq_catalog(), input$plot_compare_col)
    })

    output$plot_treatment_ui <- renderUI({
      vals <- get_plot_values()
      selectInput("plot_treatment", "Treatment", choices = vals, selected = keep_choice("plot_treatment", vals, if (length(vals) > 1) vals[2] else vals), selectize = FALSE)
    })

    output$plot_control_ui <- renderUI({
      vals <- completed_controls(completed_deseq_catalog(), input$plot_compare_col, input$plot_treatment)
      selectInput("plot_control", "Control", choices = vals, selected = keep_choice("plot_control", vals), selectize = FALSE)
    })

    output$plot_deseq_label_mode_ui <- renderUI({
      result_stamp("deseq")
      treatment_value <- value_or(input$plot_treatment, "")
      control_value <- value_or(input$plot_control, "")
      choices <- deg_table_label_choices(treatment_value, control_value)
      if (!length(choices)) choices <- available_deseq2_label_modes()
      if (!length(choices)) choices <- c("Gene ID" = "gene_id")
      default_mode <- deg_table_raw_label_mode(treatment_value, control_value)
      selected <- value_or(input$plot_deseq_label_mode, default_mode)
      if (!selected %in% unname(choices)) selected <- default_mode
      if (!selected %in% unname(choices)) selected <- unname(choices)[1]
      selectInput(
        "plot_deseq_label_mode",
        "DESeq2 result labels",
        choices = choices,
        selected = selected,
        selectize = FALSE
      )
    })

    plot_effective_label_mode <- reactive({
      result_stamp("deseq")
      req(input$plot_treatment, input$plot_control)
      selected <- value_or(input$plot_deseq_label_mode, deg_table_raw_label_mode(input$plot_treatment, input$plot_control))
      if (identical(selected, "gene_id") && identical(deg_table_raw_label_mode(input$plot_treatment, input$plot_control), "gene_name")) {
        return("gene_name")
      }
      selected
    })

    deg_raw_df <- reactive({
      req(input$deg_compare_col)
      if (identical(input$deg_compare_col, "NA")) return(NULL)
      req(input$deg_treatment, input$deg_control)
      path <- selected_deseq_file(input$deg_treatment, input$deg_control, deg_effective_label_mode(), "deg_table")
      read_deg_table(path)
    })

    output$deg_convert_ui <- renderUI({
      NULL
    })

    deg_df <- reactive({
      df <- deg_raw_df()
      if (is.null(df)) return(NULL)
      df[, !names(df) %in% c("MLE_log2FoldChange", "MLE_lfcSE"), drop = FALSE]
    })

    plot_raw_df <- reactive({
      req(input$plot_compare_col)
      if (identical(input$plot_compare_col, "NA")) return(NULL)
      req(input$plot_treatment, input$plot_control)
      path <- selected_deseq_file(input$plot_treatment, input$plot_control, plot_effective_label_mode(), "deg_table")
      read_deg_table(path)
    })

    plot_deg_df <- reactive({
      df <- plot_raw_df()
      if (is.null(df)) return(NULL)
      df
    })

    output$deg_status_ui <- renderUI({
      if (!NROW(completed_deseq_catalog())) {
        return(status_box("Differential expression results have not been generated yet.", "warning"))
      }
      if (!nrow(design_df) || !length(comparison_columns)) {
        return(status_box("The design matrix is not available yet, so comparisons cannot be selected.", "warning"))
      }
      req(input$deg_compare_col)
      if (identical(input$deg_compare_col, "NA")) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fff7e6; border: 1px solid #f0c36d; border-radius: 6px;",
          "Select a comparison column to view differential expression results."
        ))
      }
      req(input$deg_treatment, input$deg_control)
      path <- selected_deseq_file(input$deg_treatment, input$deg_control, deg_effective_label_mode(), "deg_table")
      if (!file.exists(path)) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fdeeee; border: 1px solid #efb0b0; border-radius: 6px;",
          sprintf("This comparison has not been tested: %s vs %s.", input$deg_treatment, input$deg_control)
        ))
      }
      tags$div(
        style = "margin-bottom: 12px; padding: 10px 12px; background: #eef5ff; border: 1px solid #b9d0f5; border-radius: 6px;",
        sprintf(
          "Showing DEG results for %s vs %s using %s (%s).",
          input$deg_treatment,
          input$deg_control,
          input$deg_compare_col,
          if (identical(deg_effective_label_mode(), "gene_name")) "gene names" else "gene IDs"
        )
      )
    })

    output$plot_status_ui <- renderUI({
      if (!NROW(completed_deseq_catalog())) {
        return(status_box("Differential expression outputs have not been generated yet.", "warning"))
      }
      if (identical(value_or(input$plot_subtab, "PCA"), "PCA")) {
        pca <- pca_state()
        if (!identical(pca$scale, "Variance-stabilized counts")) {
          return(status_box("This older result has no usable variance-stabilized or raw counts. PCA uses log2-transformed normalized counts.", "info"))
        }
        return(NULL)
      }
      req(input$plot_compare_col)
      if (identical(input$plot_compare_col, "NA")) {
        return(status_box("Select a comparison column to view plots for a tested comparison.", "warning"))
      }
      req(input$plot_treatment, input$plot_control)
      path <- selected_deseq_file(input$plot_treatment, input$plot_control, plot_effective_label_mode(), "deg_table")
      if (!file.exists(path)) {
        return(status_box(sprintf("This comparison has not been tested: %s vs %s.", input$plot_treatment, input$plot_control), "error"))
      }
      NULL
    })

    deg_norm_counts_df <- reactive({
      req(input$deg_compare_col)
      if (identical(input$deg_compare_col, "NA")) return(NULL)
      req(input$deg_treatment, input$deg_control)
      path <- selected_deseq_file(input$deg_treatment, input$deg_control, deg_effective_label_mode(), "normalized_counts")
      df <- read_normalized_counts(path)
      if (is.null(df)) return(NULL)
      keep_samples <- design_df$sample[design_df[[input$deg_compare_col]] %in% c(input$deg_treatment, input$deg_control)]
      keep_cols <- c("gene_label", intersect(keep_samples, colnames(df)))
      df[, keep_cols, drop = FALSE]
    })

    plot_norm_counts_df <- reactive({
      result_stamp("deseq")
      req(input$plot_compare_col)
      if (identical(input$plot_compare_col, "NA")) return(NULL)
      req(input$plot_treatment, input$plot_control)
      path <- selected_deseq_file(input$plot_treatment, input$plot_control, plot_effective_label_mode(), "normalized_counts")
      df <- read_normalized_counts(path)
      if (is.null(df)) return(NULL)
      keep_samples <- design_df$sample[design_df[[input$plot_compare_col]] %in% c(input$plot_treatment, input$plot_control)]
      keep_cols <- c("gene_label", intersect(keep_samples, colnames(df)))
      df[, keep_cols, drop = FALSE]
    })

    heatmap_rsem_df <- reactive({
      req(optional_quantifiers_enabled)
      result_stamp("rsem")
      req(input$plot_compare_col)
      if (identical(input$plot_compare_col, "NA")) return(NULL)
      req(input$plot_treatment, input$plot_control)
      df <- read_saved_count_matrix(rsem_saved_matrix_path("genes", "TPM", "gene_id"))
      if (is.null(df)) return(NULL)
      keep_samples <- design_df$sample[design_df[[input$plot_compare_col]] %in% c(input$plot_treatment, input$plot_control)]
      keep_cols <- c("gene_id", intersect(keep_samples, colnames(df)))
      df <- df[, keep_cols, drop = FALSE]
      colnames(df)[colnames(df) == "gene_id"] <- "gene_label"
      df
    })

    heatmap_source_df <- reactive({
      if (identical(value_or(input$heatmap_source, "deseq"), "rsem")) {
        heatmap_rsem_df()
      } else {
        plot_norm_counts_df()
      }
    })

    output$pca_include_values_ui <- renderUI({
      col <- value_or(input$pca_color_col, "__none__")
      if (identical(col, "__none__") || !col %in% colnames(design_df)) return(NULL)
      vals <- sort(unique(as.character(design_df[[col]])))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      selectizeInput("pca_include_values", "Include values", choices = vals, selected = vals, multiple = TRUE, options = list(dropdownParent = "body"))
    })

    pca_files <- reactive({
      result_stamp("deseq")
      unlist(lapply(c("gene_id", "gene_name"), function(mode) {
        root <- deseq2_result_dir(mode)
        files <- list.files(root, pattern = "^normalized_counts_.*\\.txt$", full.names = TRUE)
        labels <- sub("^normalized_counts_", "", tools::file_path_sans_ext(basename(files)))
        if (!length(files)) return(character())
        label_mode <- if (identical(mode, "gene_id")) "Gene ID" else "Gene name"
        stats::setNames(files, paste(gsub("_", " ", labels, fixed = TRUE), label_mode, sep = " · "))
      }), use.names = TRUE)
    })
    all_vst_paths <- file.path(deseq2_output_dirs, "pca_vst_all_samples.rds")
    pca_raw_available <- reactive(NROW(raw_count_matrix()) > 0L && requireNamespace("DESeq2", quietly = TRUE))
    pca_choices <- reactive({
      files <- pca_files()
      c(if (any(file.exists(all_vst_paths)) || pca_raw_available()) c("All samples" = "__all__"), files)
    })
    output$pca_source_ui <- renderUI({
      choices <- pca_choices()
      if (length(choices) < 2L) return(NULL)
      selectInput("pca_source", "Samples", choices = choices, selected = keep_choice("pca_source", choices), selectize = FALSE)
    })
    pca_raw_vst <- reactive({
      if (!pca_raw_available()) return(NULL)
      tryCatch(vst_from_raw_counts(raw_count_matrix(), samples), error = function(e) NULL)
    })
    pca_state <- reactive({
      result_stamp("deseq")
      choices <- pca_choices()
      validate(need(NROW(completed_deseq_catalog()) && length(choices) > 0L, "PCA requires the counts from a completed DESeq2 run."))
      path <- input$pca_source
      if (!length(path) || !path %in% choices) path <- choices[[1L]]
      all_samples <- identical(path, "__all__")
      vst_paths <- if (all_samples) all_vst_paths else {
        file.path(dirname(path), paste0(sub("^normalized_counts_", "pca_vst_", tools::file_path_sans_ext(basename(path))), ".rds"))
      }
      vsts <- vst_paths[file.exists(vst_paths)]
      vst <- if (length(vsts)) tryCatch(readRDS(vsts[[1]]), error = function(e) NULL) else NULL
      if (!is.matrix(vst) || !is.numeric(vst) || any(!is.finite(vst))) vst <- pca_raw_vst()
      norm <- if (all_samples) NULL else read_normalized_counts(path)
      selected_samples <- if (all_samples) samples else intersect(samples, names(norm))
      if (!is.null(vst) && length(intersect(selected_samples, colnames(vst))) >= 2L) {
        return(list(mat = vst[, intersect(selected_samples, colnames(vst)), drop = FALSE], scale = "Variance-stabilized counts"))
      }
      validate(need(!all_samples, "Variance stabilization is unavailable for all samples. Select a completed comparison."))
      mat <- expression_matrix_from_df(norm, samples)
      validate(need(!is.null(mat), "Select a completed comparison with normalized counts for at least two samples."))
      list(mat = log2(mat + 1), scale = "log2(normalized counts + 1)")
    })
    draw_current_pca <- function() {
      pca <- pca_state()
      color_col <- value_or(input$pca_color_col, "__none__")
      if (identical(color_col, "__none__")) color_col <- ""
      draw_pca_plot(
        pca$mat,
        metadata = design_df,
        color_col = color_col,
        include_values = value_or(input$pca_include_values, character(0)),
        label_samples = isTRUE(input$pca_label_samples),
        scale_label = pca$scale
      )
    }
    output$pca_plot <- renderPlot(draw_current_pca(), res = 96)
    register_plot_export("pca", draw_current_pca, function() {
      path <- keep_choice("pca_source", pca_choices())
      if (identical(path, "__all__")) "PCA_all_samples" else sub("^normalized_counts", "PCA", tools::file_path_sans_ext(basename(path)))
    }, function() c(8, 6))

    observe({
      req(identical(input$main_tabs, "Differential Expression"))
      df <- deg_df()
      if (is.null(df)) {
        updateSelectizeInput(session, "deg_gene_query", choices = character(0), selected = character(0), server = TRUE)
      } else {
        updateSelectizeInput(session, "deg_gene_query", choices = df$gene_label, selected = intersect(isolate(input$deg_gene_query), df$gene_label), server = TRUE)
      }
    })

    observe({
      req(identical(input$main_tabs, "Differential Expression"))
      df <- deg_df()
      if (is.null(df)) {
        updateTextAreaInput(session, "deg_up_genes", value = "")
        updateTextAreaInput(session, "deg_down_genes", value = "")
      } else {
        gene_map <- NULL
        if ("gene_label" %in% colnames(df) && looks_like_gene_id(df$gene_label)) {
          gene_map <- get_gtf_map(detect_species_from_ids(df$gene_label))
        }
        gene_lists <- make_enrichr_gene_lists(
          df,
          p_col = value_or(input$deg_p_col, "padj"),
          p_cutoff = value_or(input$deg_p_cutoff, 0.05),
          lfc_cutoff = value_or(input$deg_lfc_cutoff, 0),
          gene_map = gene_map
        )
        updateTextAreaInput(session, "deg_up_genes", value = paste(gene_lists$up, collapse = "\n"))
        updateTextAreaInput(session, "deg_down_genes", value = paste(gene_lists$down, collapse = "\n"))
      }
    })

    observe({
      req(identical(input$main_tabs, "Plots"))
      req(identical(input$plot_subtab, "Heatmap"))
      df <- heatmap_source_df()
      if (is.null(df)) {
        updateSelectizeInput(session, "heatmap_genes", choices = character(0), selected = character(0), server = TRUE)
      } else {
        updateSelectizeInput(session, "heatmap_genes", choices = df$gene_label, selected = isolate(input$heatmap_genes), server = TRUE)
      }
    })

    observe({
      req(identical(input$main_tabs, "Plots"))
      req(identical(input$plot_subtab, "Volcano"))
      df <- plot_deg_df()
      if (is.null(df)) {
        updateSelectizeInput(session, "volcano_label_genes", choices = character(0), selected = character(0), server = TRUE)
      } else {
        updateSelectizeInput(session, "volcano_label_genes", choices = df$gene_label, selected = isolate(input$volcano_label_genes), server = TRUE)
      }
    })

    volcano_plot_state <- reactive({
      df <- plot_deg_df()
      req(!is.null(df))
      p_col <- value_or(input$volcano_p_col, "padj")
      validate(need(p_col %in% colnames(df), "Selected p-value column is not present in the DEG table."))
      color_p <- input$volcano_p_cutoff
      color_lfc <- input$volcano_lfc_cutoff
      valid_p <- function(x) isTRUE(length(x) == 1 && is.finite(x) && x >= 0 && x <= 1)
      valid_lfc <- function(x) isTRUE(length(x) == 1 && is.finite(x) && x >= 0)
      validate(need(valid_p(color_p), "Enter a color p-value from 0 to 1."),
               need(valid_lfc(color_lfc), "Enter a nonnegative color fold-change cutoff."))
      plot_df <- prepare_volcano_df(df, p_col, color_p, color_lfc)
      validate(need(NROW(plot_df) > 0, "No usable log2FoldChange and p-value rows were found."))
      mode <- value_or(input$volcano_label_mode, "top")
      max_labels <- input$volcano_max_labels
      label_p <- input$volcano_label_p_cutoff
      label_lfc <- input$volcano_label_lfc_cutoff
      if (identical(mode, "top")) {
        validate(need(valid_p(label_p), "Enter a label p-value from 0 to 1."),
                 need(valid_lfc(label_lfc), "Enter a nonnegative label fold-change cutoff."),
                 need(isTRUE(length(max_labels) == 1 && is.finite(max_labels) && max_labels >= 0 &&
                               max_labels <= 100 && max_labels == floor(max_labels)), "Enter a whole number of labels from 0 to 100."))
      }
      label_rows <- volcano_label_rows(plot_df, mode, input$volcano_label_genes, max_labels, label_p, label_lfc)
      y_limits <- NULL
      if (identical(input$volcano_auto_y, FALSE)) {
        lower <- input$volcano_y_min
        upper <- input$volcano_y_max
        validate(need(length(lower) == 1 && is.finite(lower) && lower >= 0,
                      "Enter a finite, nonnegative Y-axis minimum."),
                 need(length(upper) == 1 && is.finite(upper) && upper > lower,
                      "Enter a finite Y-axis maximum greater than the minimum."))
        y_limits <- c(lower, upper)
      }
      list(plot_df = plot_df, label_rows = label_rows, p_col = p_col, color_p = color_p,
           color_lfc = color_lfc, y_limits = y_limits)
    })

    render_current_volcano <- function(vp) {
      draw_volcano_plot(
        vp$plot_df,
        label_rows = vp$label_rows,
        title = sprintf("%s vs %s", value_or(input$plot_treatment, "treatment"), value_or(input$plot_control, "control")),
        p_col = vp$p_col,
        p_cutoff = vp$color_p,
        lfc_cutoff = vp$color_lfc,
        y_limits = vp$y_limits,
        style = value_or(input$volcano_style, "publication"),
        palette_style = value_or(input$volcano_palette, "publication"),
        point_size = value_or(input$volcano_point_size, 1.4),
        point_alpha = value_or(input$volcano_point_alpha, 0.72),
        label_size = value_or(input$volcano_label_size, 3),
        show_thresholds = isTRUE(input$volcano_show_thresholds),
        show_grid = isTRUE(input$volcano_show_grid),
        font_family = value_or(input$volcano_font_family, "sans")
      )
    }

    draw_current_volcano <- function() render_current_volcano(volcano_plot_state())
    heatmap_selected_genes <- reactive({
      if (identical(input$heatmap_gene_mode, "manual")) {
        return(value_or(input$heatmap_genes, character(0)))
      }
      df <- plot_deg_df()
      req(!is.null(df))
      rank_col <- value_or(input$heatmap_rank_p_col, "padj")
      req(rank_col %in% colnames(df), "log2FoldChange" %in% colnames(df))
      pvals <- suppressWarnings(as.numeric(df[[rank_col]]))
      lfc <- suppressWarnings(as.numeric(df$log2FoldChange))
      genes <- as.character(df$gene_label)
      keep <- !is.na(genes) & nzchar(genes) & !is.na(pvals) & !is.na(lfc)
      work <- data.frame(gene = genes[keep], pval = pvals[keep], lfc = lfc[keep], stringsAsFactors = FALSE)
      work <- work[order(work$pval, -abs(work$lfc)), , drop = FALSE]
      total_n <- max(1, as.integer(value_or(input$heatmap_total_genes, 20)))
      if (isTRUE(input$heatmap_equal_split)) {
        up_n <- floor(total_n / 2)
        down_n <- floor(total_n / 2)
        if (total_n %% 2 == 1) up_n <- up_n + 1
      } else {
        up_n <- total_n
        down_n <- total_n
      }
      up_genes <- head(work$gene[work$lfc > 0], up_n)
      down_genes <- head(work$gene[work$lfc < 0], down_n)
      if (!isTRUE(input$heatmap_equal_split)) {
        combined <- unique(c(up_genes, down_genes))
        return(head(combined, total_n))
      }
      unique(c(up_genes, down_genes))
    })

    if (DT_AVAILABLE) {
      output$deg_table <- DT::renderDT({
        df <- deg_df()
        req(!is.null(df))
        df <- sort_deg_table(df, sort_mode = value_or(input$deg_sort_mode, "up"), p_col = input$deg_p_col)
        q <- input$deg_gene_query
        if (is.null(q) || !nzchar(trimws(q))) {
          show_df <- df
        } else {
          hits <- df[tolower(df$gene_label) == tolower(trimws(q)), , drop = FALSE]
          show_df <- if (nrow(hits) == 0) df else hits
        }
        simple_dt(show_df, page_length = 50)
      }, server = FALSE)
    } else {
      output$deg_table <- renderTable({
        df <- deg_df()
        req(!is.null(df))
        df <- sort_deg_table(df, sort_mode = value_or(input$deg_sort_mode, "up"), p_col = input$deg_p_col)
        q <- input$deg_gene_query
        if (is.null(q) || !nzchar(trimws(q))) {
          show_df <- format_deg_table(df)
        } else {
          hits <- df[tolower(df$gene_label) == tolower(trimws(q)), , drop = FALSE]
          show_df <- if (nrow(hits) == 0) format_deg_table(df) else format_deg_table(hits)
        }
        rownames(show_df) <- make.unique(as.character(show_df$gene_label))
        show_df$gene_label <- NULL
        show_df
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = TRUE)
    }

    output$deg_all_pca_ui <- renderUI({
      if (!NROW(completed_deseq_catalog())) return(tags$p("PCA has not been generated yet."))
      req(input$deg_compare_col)
      if (identical(input$deg_compare_col, "NA")) return(NULL)
      pca_path <- pca_all_plot_path(input$deg_compare_col)
      if (!file.exists(pca_path)) {
        return(tags$p("All-sample PCA has not been generated yet. Re-run DESeq2 once to create it."))
      }
      tags$img(src = result_file_url(deseq2_dir, basename(pca_path)), style = "max-width: 100%; border: 1px solid #ddd;")
    })

    output$deg_pca_ui <- renderUI({
      if (!NROW(completed_deseq_catalog())) return(tags$p("PCA has not been generated yet."))
      req(input$deg_compare_col)
      if (identical(input$deg_compare_col, "NA")) return(NULL)
      req(input$deg_treatment, input$deg_control)
      pca_path <- pca_plot_path(input$deg_compare_col, input$deg_treatment, input$deg_control)
      if (!file.exists(pca_path)) {
        return(tags$p("PCA has not been generated for this comparison."))
      }
      tags$img(src = result_file_url(deseq2_dir, basename(pca_path)), style = "max-width: 100%; border: 1px solid #ddd;")
    })

    heatmap_plot_state <- reactive({
      df <- heatmap_source_df()
      req(!is.null(df))
      genes <- heatmap_selected_genes()
      validate(need(length(genes) > 0, "Select one or more genes to plot."))
      hits <- df[df$gene_label %in% genes, , drop = FALSE]
      validate(need(nrow(hits) > 0, "None of the selected genes were found in the normalized counts table."))
      rownames(hits) <- hits$gene_label
      mat <- as.matrix(hits[, setdiff(colnames(hits), "gene_label"), drop = FALSE])
      storage.mode(mat) <- "numeric"
      ann_col <- NULL
      ann_choices <- value_or(input$heatmap_annotation_cols, character(0))
      if (length(ann_choices) > 0) {
        ann_col <- design_df[match(colnames(mat), design_df$sample), ann_choices, drop = FALSE]
        rownames(ann_col) <- colnames(mat)
      }
      if (!isTRUE(input$heatmap_cluster_cols)) {
        order_col <- value_or(input$heatmap_order_col, "")
        if (nzchar(order_col) && order_col %in% colnames(design_df)) {
          order_vals <- design_df[match(colnames(mat), design_df$sample), order_col, drop = TRUE]
          ord <- order(order_vals, colnames(mat))
          mat <- mat[, ord, drop = FALSE]
          if (!is.null(ann_col)) ann_col <- ann_col[ord, , drop = FALSE]
        }
      }
      if (isTRUE(input$heatmap_scale_rows)) {
        mat <- t(scale(t(mat)))
        mat[is.na(mat)] <- 0
      }
      list(mat = mat, ann_col = ann_col)
    })

    draw_current_heatmap <- function() {
      hp <- heatmap_plot_state()
      validate(need(ncol(hp$mat) > 0L, "No expression columns match the samples in this comparison."))
      heatmap_theme <- value_or(input$heatmap_theme, "publication")
      hm_colors <- heatmap_palette_colors(input$heatmap_palette, heatmap_theme)
      rows <- nrow(hp$mat)
      samples <- ncol(hp$mat)
      page <- grDevices::dev.size("in")
      row_size <- value_or(input$heatmap_row_font_size, "auto")
      col_size <- value_or(input$heatmap_col_font_size, "auto")
      auto_rows <- identical(row_size, "auto")
      # Reserve the label column first. Once pheatmap lays out the title,
      # trees and annotation tracks, fit the gene type to the actual row pitch.
      gene_size <- if (auto_rows) heatmap_gene_font(page[2] * 72 / rows) else as.numeric(row_size)
      family <- heatmap_font_family(input$heatmap_font_family)
      angle <- value_or(input$heatmap_col_angle, "45")
      labels <- value_or(input$heatmap_show_col_names, "auto")
      show_samples <- isTRUE(labels) || identical(labels, "show")
      usable_width <- 0.8 * page[1]
      if (isTRUE(input$heatmap_show_row_names)) {
        usable_width <- usable_width - max(graphics::strwidth(rownames(hp$mat), units = "in", cex = gene_size / graphics::par("ps"), family = family))
      }
      theta <- as.numeric(angle) * pi / 180
      # At ten points, how far apart do adjacent sample labels have to be?
      text_width <- max(graphics::strwidth(colnames(hp$mat), units = "in", cex = 10 / graphics::par("ps"), family = family))
      label_space <- if (abs(sin(theta)) < 0.01) text_width else 10 / (72 * abs(sin(theta)))
      fit_size <- 10 * usable_width / (samples * max(label_space, 0.01) * 1.15)
      label_size <- if (identical(col_size, "auto")) max(7, min(12, floor(2 * fit_size) / 2)) else as.numeric(col_size)
      if (identical(labels, "auto")) show_samples <- samples == 1L || label_size <= fit_size
      annotation_colors <- lapply(hp$ann_col, function(values) {
        if (is.numeric(values)) return(grDevices::hcl.colors(5, "YlGnBu", rev = TRUE))
        levels <- sort(unique(as.character(values[!is.na(values)])))
        palette <- c("#46768a", "#dc9a5d", "#568674", "#9077a2", "#b69a51", "#b77882", "#6985ad", "#637478")
        if (length(levels) > length(palette)) palette <- grDevices::hcl.colors(length(levels), "Dark 3")
        stats::setNames(head(palette, length(levels)), levels)
      })
      scale_label <- if (isTRUE(input$heatmap_scale_rows)) "Row z-score" else if (identical(input$heatmap_source, "rsem")) "RSEM TPM" else "Normalized counts"
      contrast <- paste(input$plot_treatment, "vs", input$plot_control)
      heading <- paste(strwrap(contrast, width = max(18, floor(grDevices::dev.size("in")[[1]] * 7))), collapse = "\n")
      subtitle <- sprintf("%s  |  %d %s × %d %s", scale_label, rows, if (rows == 1L) "gene" else "genes",
        samples, if (samples == 1L) "sample" else "samples")
      chart <- pheatmap::pheatmap(
        hp$mat,
        main = paste(heading, subtitle, sep = "\n"),
        annotation_col = hp$ann_col,
        annotation_colors = annotation_colors,
        cluster_rows = isTRUE(input$heatmap_cluster_rows) && nrow(hp$mat) > 1L,
        cluster_cols = isTRUE(input$heatmap_cluster_cols) && ncol(hp$mat) > 1L,
        treeheight_row = 32, treeheight_col = 32,
        scale = "none",
        fontsize = 10,
        fontsize_row = gene_size, fontsize_col = label_size,
        fontfamily = family, angle_col = angle,
        show_rownames = isTRUE(input$heatmap_show_row_names),
        show_colnames = show_samples,
        annotation_names_col = isTRUE(input$heatmap_show_annotation_names),
        clustering_distance_rows = value_or(input$heatmap_distance, "euclidean"),
        clustering_distance_cols = value_or(input$heatmap_distance, "euclidean"),
        clustering_method = value_or(input$heatmap_cluster_method, "complete"),
        border_color = heatmap_border_color(input$heatmap_border_style, heatmap_theme),
        color = hm_colors,
        breaks = heatmap_color_breaks(hp$mat, hm_colors),
        silent = TRUE
      )
      grid::grid.newpage()
      # The label row can extend outside the matrix: a 45-degree label ends
      # at its column centre, even if that puts its first letter off the page.
      matrix_cell <- chart$gtable$layout[match("matrix", chart$gtable$layout$name), ]
      matrix_col <- matrix_cell$l
      if (auto_rows && isTRUE(input$heatmap_show_row_names)) {
        row_pitch <- grid::convertHeight(chart$gtable$heights[matrix_cell$t], "bigpts", valueOnly = TRUE) / rows
        gene_size <- heatmap_gene_font(row_pitch)
        row_index <- match("row_names", chart$gtable$layout$name)
        row_names <- chart$gtable$grobs[[row_index]]
        row_names$gp$fontsize <- gene_size
        # With many genes or a small custom export, keep every matrix row but
        # label only as many as will fit. Positions follow the clustered order.
        every <- min(rows, ceiling(gene_size * 1.15 / max(0.01, row_pitch)))
        if (every > 1L) {
          keep <- seq.int(1L, rows, by = every)
          row_names$label <- row_names$label[keep]
          row_names$y <- row_names$y[keep]
          subtitle <- sprintf("%s  |  %d labeled", subtitle, length(keep))
        }
        chart$gtable$grobs[[row_index]] <- row_names
      }
      width <- grid::convertWidth(chart$gtable$widths, "in", valueOnly = TRUE)
      pad <- c(left = 5, right = 5) / 72
      if (show_samples) {
        col_names <- chart$gtable$grobs[[match("col_names", chart$gtable$layout$name)]]
        centres <- as.numeric(col_names$x)
        x <- sum(width[seq_len(matrix_col - 1L)]) + centres * width[matrix_col]
        txt <- graphics::strwidth(col_names$label, units = "in", cex = label_size / graphics::par("ps"), family = family)
        theta <- as.numeric(angle) * pi / 180
        horizontal <- txt * cos(theta)
        left <- pmax(col_names$hjust * horizontal, -(1 - col_names$hjust) * horizontal)
        right <- pmax((1 - col_names$hjust) * horizontal, -col_names$hjust * horizontal)
        # Allow for the font's height projected onto the x-axis, too.
        edge <- (5 + label_size * abs(sin(theta))) / 72
        page_width <- grDevices::dev.size("in")[[1]]
        pad["left"] <- max(pad["left"], (edge + left - x + centres * pad["right"]) / (1 - centres))
        pad["right"] <- max(pad["right"], (edge + right + x - page_width + (1 - centres) * pad["left"]) / centres)
      }
      # Keep a drawable matrix on small custom exports, even with very long IDs.
      pad <- pad * min(1, max(0, width[matrix_col] / 2) / sum(pad))
      chart$gtable$widths[matrix_col] <- chart$gtable$widths[matrix_col] - grid::unit(sum(pad), "in")
      chart$gtable <- gtable::gtable_add_cols(chart$gtable, grid::unit(pad["left"], "in"), pos = 0)
      chart$gtable <- gtable::gtable_add_cols(chart$gtable, grid::unit(pad["right"], "in"))
      # pheatmap reserves two title lines above the matrix. Use the full figure
      # width so long contrasts do not compete with row labels and legends.
      title <- match("main", chart$gtable$layout$name)
      chart$gtable$layout$l[title] <- 1L
      chart$gtable$layout$r[title] <- length(chart$gtable$widths)
      title_grob <- grid::textGrob(heading, x = grid::unit(5, "pt"), y = grid::unit(1, "npc") - grid::unit(3, "pt"),
        just = c("left", "top"), gp = grid::gpar(fontfamily = family, fontface = "bold", fontsize = 14, col = "#202936"))
      chart$gtable$grobs[[title]] <- grid::grobTree(
        title_grob,
        grid::textGrob(subtitle, x = title_grob$x, y = title_grob$y - grid::grobHeight(title_grob) - grid::unit(4, "pt"), just = c("left", "top"),
          gp = grid::gpar(fontfamily = family, fontsize = 10, col = "#475569")))
      grid::grid.draw(chart$gtable)
      invisible(NULL)
    }
    # Use the same physical dimensions for the preview and export. CSS scales
    # the complete preview on narrow screens without recomputing the layout.
    register_comparison_figure <- function(id, draw, default_size) {
      force(id)
      force(draw)
      prefix <- paste0("export_", id, "_")
      pixels <- reactive(round(comparison_preview_ppi * comparison_figure_inches(input[[paste0(prefix, "width")]],
        input[[paste0(prefix, "height")]], default_size())))
      output[[paste0("deg_", id, "_plot")]] <- renderPlot(draw(), res = comparison_preview_ppi, execOnResize = TRUE,
        width = function() pixels()[1L], height = function() pixels()[2L],
        alt = reactive(sprintf("%s for %s vs %s", if (id == "volcano") "Volcano plot" else "Expression heatmap",
                               input$plot_treatment, input$plot_control)))
      register_plot_export(id, draw, function() {
        paste(id, input$plot_compare_col, input$plot_treatment, "vs", input$plot_control,
              plot_effective_label_mode(), sep = "_")
      }, default_size)
    }
    register_comparison_figure("volcano", draw_current_volcano, function() volcano_figure_size)
    register_comparison_figure("heatmap", draw_current_heatmap, function() heatmap_default_size(nrow(heatmap_plot_state()$mat)))
  }

  {
    get_gsea_values <- reactive({
      if (is.null(input$gsea_compare_col) || identical(input$gsea_compare_col, "NA") || !nzchar(input$gsea_compare_col)) {
        return(character(0))
      }
      completed_treatments(completed_gsea_catalog(), input$gsea_compare_col)
    })

    output$gsea_treatment_ui <- renderUI({
      vals <- get_gsea_values()
      selectInput("gsea_treatment", "Treatment", choices = vals, selected = keep_choice("gsea_treatment", vals, if (length(vals) > 1) vals[2] else vals), selectize = FALSE)
    })

    output$gsea_control_ui <- renderUI({
      vals <- completed_controls(completed_gsea_catalog(), input$gsea_compare_col, input$gsea_treatment)
      selectInput("gsea_control", "Control", choices = vals, selected = keep_choice("gsea_control", vals), selectize = FALSE)
    })

    gsea_comp_dir <- reactive({
      result_stamp("gsea")
      req(input$gsea_compare_col)
      if (identical(input$gsea_compare_col, "NA")) return(NULL)
      req(input$gsea_treatment, input$gsea_control)
      gseapy_comparison_dir(input$gsea_treatment, input$gsea_control)
    })

    output$gsea_collection_ui <- renderUI({
      req(identical(input$main_tabs, "GSEA"))
      comp_dir <- gsea_comp_dir()
      collections <- list_gseapy_collections(comp_dir)
      selectInput("gsea_collection", "Pathway collection", choices = collections, selected = keep_choice("gsea_collection", collections), selectize = FALSE)
    })

    gsea_report_df <- reactive({
      comp_dir <- gsea_comp_dir()
      req(!is.null(comp_dir), input$gsea_collection)
      read_gseapy_report(comp_dir, input$gsea_collection)
    })

    output$gsea_pathway_ui <- renderUI({
      req(identical(input$main_tabs, "GSEA"))
      df <- gsea_report_df()
      pathways <- if (is.null(df)) character(0) else df$Term
      selectizeInput("gsea_pathway", "Pathway", choices = pathways, selected = keep_choice("gsea_pathway", pathways), multiple = FALSE, options = list(dropdownParent = "body"))
    })

    output$gsea_status_ui <- renderUI({
      if (!NROW(completed_gsea_catalog())) {
        return(status_box("GSEA results have not been generated yet.", "warning"))
      }
      if (!nrow(design_df) || !length(comparison_columns)) {
        return(status_box("The design matrix is not available yet, so comparisons cannot be selected.", "warning"))
      }
      req(input$gsea_compare_col)
      if (identical(input$gsea_compare_col, "NA")) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fff7e6; border: 1px solid #f0c36d; border-radius: 6px;",
          "Select a comparison column to view GSEA results."
        ))
      }
      req(input$gsea_treatment, input$gsea_control)
      comp_dir <- gsea_comp_dir()
      if (is.null(comp_dir) || !dir.exists(comp_dir)) {
        return(tags$div(
          style = "margin-bottom: 12px; padding: 10px 12px; background: #fdeeee; border: 1px solid #efb0b0; border-radius: 6px;",
          sprintf("This comparison has not been tested for GSEA: %s vs %s.", input$gsea_treatment, input$gsea_control)
        ))
      }
      tags$div(
        style = "margin-bottom: 12px; padding: 10px 12px; background: #eef5ff; border: 1px solid #b9d0f5; border-radius: 6px;",
        if ("Ranking" %in% names(gsea_report_df())) {
          sprintf("Signed DESeq2 Wald ranking. Positive scores favor %s. Negative scores favor %s.", input$gsea_treatment, input$gsea_control)
        } else {
          sprintf("Saved enrichment report for %s vs %s.", input$gsea_treatment, input$gsea_control)
        }
      )
    })

    gsea_overview <- reactive({
      report <- req(gsea_report_df())
      fields <- intersect(c("Term", "NES", "FDR q-val", "NOM p-val", "Tag %", "Gene %"), names(report))
      report[, fields, drop = FALSE]
    })
    output$download_gsea_report <- downloadHandler(
      filename = function() download_filename(paste(input$gsea_treatment, "vs", input$gsea_control, input$gsea_collection, sep = "_")),
      content = function(file) write_csv_download(gsea_report_df(), file)
    )
    if (DT_AVAILABLE) {
      output$gsea_pathway_table <- DT::renderDT({
        df <- gsea_report_df()
        req(!is.null(df), input$gsea_pathway)
        hit <- df[df$Term == input$gsea_pathway, , drop = FALSE]
        if (!nrow(hit)) return(NULL)
        simple_dt(hit, page_length = 5, scroll_y = "180px", dom = "t")
      }, server = FALSE)

      output$gsea_all_pathways_table <- DT::renderDT({
        df <- gsea_overview()
        req(!is.null(df))
        simple_dt(df, page_length = 50)
      }, server = FALSE)
    } else {
      output$gsea_pathway_table <- renderTable({
        df <- gsea_report_df()
        req(!is.null(df), input$gsea_pathway)
        hit <- df[df$Term == input$gsea_pathway, , drop = FALSE]
        if (!nrow(hit)) return(NULL)
        format_gsea_table(hit)
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = FALSE)

      output$gsea_all_pathways_table <- renderTable({
        df <- gsea_overview()
        req(!is.null(df))
        format_gsea_table(df)
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = FALSE)
    }

    chart_pathways <- reactive({
      report <- gsea_report_df()
      validate(need(all(c("NES", "Term", "FDR q-val") %in% names(report)), "This report needs pathway names, NES and FDR to draw a chart."))
      nes <- suppressWarnings(as.numeric(report$NES))
      fdr <- suppressWarnings(as.numeric(report[["FDR q-val"]]))
      keep <- is.finite(nes) & is.finite(fdr) & fdr <= as.numeric(value_or(input$gsea_chart_fdr, .05))
      direction <- value_or(input$gsea_chart_direction, "both")
      if (direction == "up") keep <- keep & nes > 0
      if (direction == "down") keep <- keep & nes < 0
      df <- data.frame(term = as.character(report$Term), nes = nes, fdr = fdr)[keep, , drop = FALSE]
      head(df[order(df$fdr, -abs(df$nes), df$term), , drop = FALSE], as.integer(value_or(input$gsea_chart_limit, 10)))
    })
    pathway_figure <- reactive({
      df <- chart_pathways()
      req(nrow(df) > 0)
      df$term <- factor(df$term, levels = unique(df$term[order(df$nes)]))
      ggplot2::ggplot(df, ggplot2::aes(nes, term, fill = nes > 0)) +
        ggplot2::geom_col(width = .63) + ggplot2::geom_vline(xintercept = 0, colour = "#475569") +
        ggplot2::scale_fill_manual(values = c("TRUE" = "#b74924", "FALSE" = "#21669a"), guide = "none") +
        ggplot2::scale_y_discrete(labels = function(x) vapply(gsub("_", " ", x), function(y) paste(strwrap(y, 32), collapse = "\n"), character(1))) +
        ggplot2::labs(x = "Normalized enrichment score (NES)", y = NULL,
                      title = paste(input$gsea_treatment, "vs", input$gsea_control), subtitle = input$gsea_collection) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                       plot.title = ggplot2::element_text(face = "bold"))
    })
    output$gsea_chart_ui <- renderUI({
      df <- chart_pathways()
      if (!nrow(df)) return(status_box("No pathways meet these filters. Select All tested or change the direction to explore the report.", "info"))
      div(class = "rna-figure", plotOutput("gsea_nes_chart", height = paste0(125 + 53 * nrow(df), "px")))
    })
    output$gsea_chart_available <- reactive(nrow(chart_pathways()) > 0L)
    outputOptions(output, "gsea_chart_available", suspendWhenHidden = FALSE)
    draw_current_gsea <- function() print(pathway_figure())
    output$gsea_nes_chart <- renderPlot(draw_current_gsea(), res = 96)
    register_plot_export("gsea", draw_current_gsea, function() {
      paste("GSEA", input$gsea_collection, input$gsea_treatment, "vs", input$gsea_control, sep = "_")
    }, function() c(9, 2 + .55 * nrow(chart_pathways())))
    output$gsea_summary_plots_ui <- renderUI({
      result_stamp("gsea_plots")
      req(input$gsea_treatment, input$gsea_control, input$gsea_collection)
      comp_dir <- gsea_comp_dir()
      report_path <- gseapy_report_path(comp_dir, input$gsea_collection)
      plot_dir <- if (!is.null(report_path)) dirname(report_path) else comp_dir
      plot_rel <- function(filename) {
        if (is.null(plot_dir) || !dir.exists(plot_dir)) return(NULL)
        full <- file.path(plot_dir, filename)
        size <- file.size(full)
        if (is.na(size) || size <= 0) return(NULL)
        result_file_url(gseapy_dir, substring(full, nchar(gseapy_dir) + 2L))
      }
      dotplot_rel <- plot_rel(sprintf("DotPlot_Top10.%s.png", input$gsea_collection))
      enrich_rel <- plot_rel(sprintf("EnrichmentPlot_Top10.%s.png", input$gsea_collection))
      if (is.null(dotplot_rel) && is.null(enrich_rel)) return(NULL)
      saved_plot <- function(rel, title) {
        if (is.null(rel)) return(NULL)
        div(class = "rna-figure",
            tags$img(src = rel, alt = title, style = "max-width: 100%;"),
            tags$p(tags$a(href = rel, download = NA, paste("Download", title))))
      }
      tags$details(tags$summary("Saved pipeline figures"),
        saved_plot(dotplot_rel, "pathway dot plot"),
        saved_plot(enrich_rel, "enrichment overview"))
    })

    output$gsea_pathway_plots_ui <- renderUI({
      result_stamp("gsea_plots")
      req(input$gsea_treatment, input$gsea_control, input$gsea_collection, input$gsea_pathway)
      pdf_rel <- pathway_pdf_relpath(input$gsea_treatment, input$gsea_control, input$gsea_collection, input$gsea_pathway, heatmap = FALSE)
      heatmap_rel <- pathway_pdf_relpath(input$gsea_treatment, input$gsea_control, input$gsea_collection, input$gsea_pathway, heatmap = TRUE)
      if (is.null(pdf_rel) && is.null(heatmap_rel)) {
        return(tags$p("No pathway-specific plot files found for this pathway."))
      }
      plot_block <- function(title, rel) {
        if (is.null(rel)) return(NULL)
        original <- result_file_url(gseapy_dir, rel)
        preview <- pdf_preview_url(rel)
        if (!is.null(preview)) {
          return(tags$div(
            tags$h5(title),
            tags$img(src = preview, alt = title, style = "width: 100%; max-width: 100%; border: 1px solid #ddd; margin-bottom: 12px;"),
            tags$p(tags$a(href = original, download = NA, "Download original PDF"))
          ))
        }
        pdf_canvas_block(title, original)
      }
      tags$div(
        plot_block("Enrichment Plot", pdf_rel),
        plot_block("Pathway Heatmap", heatmap_rel)
      )
    })
  }

  if (optional_quantifiers_enabled) {
    kallisto_conversion_status <- reactiveVal(NULL)
    kallisto_table_loaded <- reactiveVal(FALSE)

    observe({
      paths <- as.character(result_stamp("kallisto")$path)
      samples <- sort(unique(basename(dirname(paths[basename(paths) == "abundance.tsv"]))))
      updateSelectInput(session, "kallisto_sample", choices = samples, selected = keep_choice("kallisto_sample", samples))
    })
    observeEvent(input$kallisto_load_table, {
      kallisto_table_loaded(TRUE)
    }, ignoreInit = TRUE)

    observeEvent(list(input$kallisto_view_mode, if (identical(input$kallisto_view_mode, "sample")) input$kallisto_sample,
                      input$kallisto_sample_filter_col, input$kallisto_filter_col, input$kallisto_matrix_metric, input$kallisto_label_mode), {
      kallisto_table_loaded(FALSE)
      kallisto_conversion_status(NULL)
    }, ignoreInit = TRUE)

    get_kallisto_matrix <- reactive({
      result_stamp("kallisto")
      req(input$kallisto_matrix_metric)
      label_mode <- value_or(input$kallisto_label_mode, "target_id")
      if (identical(label_mode, "gene_name")) {
        base_path <- kallisto_saved_matrix_path(input$kallisto_matrix_metric, "target_id")
        converted_path <- gene_name_matrix_path(base_path)
        if (file.exists(base_path) && (!file.exists(converted_path) || file.mtime(converted_path) < file.mtime(base_path))) {
          res <- save_gene_name_matrix(base_path, "kallisto")
          kallisto_conversion_status(res$message)
          if (!isTRUE(res$ok)) return(read_saved_count_matrix(base_path))
        }
      }
      matrix_path <- kallisto_saved_matrix_path(input$kallisto_matrix_metric, label_mode)
      read_saved_count_matrix(matrix_path)
    })

    output$kallisto_convert_ui <- renderUI({
      result_stamp("kallisto")
      req(input$kallisto_matrix_metric)
      base_path <- kallisto_saved_matrix_path(input$kallisto_matrix_metric, "target_id")
      converted_path <- gene_name_matrix_path(base_path)
      if (!file.exists(base_path) && !file.exists(converted_path)) {
        return(tags$span(class = "tiny-note", "Saved Kallisto matrix not found yet. Run the Kallisto step first."))
      }
      if (identical(value_or(input$kallisto_label_mode, "target_id"), "gene_name")) {
        if (file.exists(converted_path) && (!file.exists(base_path) || file.mtime(converted_path) >= file.mtime(base_path))) {
          return(tags$span(class = "tiny-note", "Using saved Kallisto gene-name matrix."))
        }
      }
      NULL
    })

    output$kallisto_status_ui <- renderUI({
      if (!NROW(result_stamp("kallisto"))) {
        return(status_box("Kallisto transcript abundance has not been generated yet.", "warning"))
      }
      if (!isTRUE(kallisto_table_loaded())) {
        return(status_box("Choose Kallisto settings, then click 'Load Kallisto table' to render the table.", "info"))
      }
      if (identical(input$kallisto_view_mode, "matrix")) {
        matrix_path <- kallisto_saved_matrix_path(value_or(input$kallisto_matrix_metric, "tpm"), value_or(input$kallisto_label_mode, "target_id"))
        if (file.exists(matrix_path)) {
          msg <- kallisto_conversion_status()
          if (is.null(msg) || !nzchar(msg)) msg <- sprintf("Using saved Kallisto matrix: %s", matrix_path)
          return(status_box(msg, "info"))
        }
        return(status_box("Saved Kallisto matrix has not been generated yet. Run the Kallisto step to build it in the counts folder.", "warning"))
      }
      NULL
    })

    observe({
      req(identical(input$main_tabs, "Counts"))
      req(identical(input$counts_subtab, "Kallisto"))
      req(identical(input$kallisto_view_mode, "sample"))
      req(isTRUE(kallisto_table_loaded()))
      req(input$kallisto_sample_filter_col)
      if (identical(input$kallisto_sample_filter_col, "all")) {
        updateSelectizeInput(
          session,
          "kallisto_sample_filter_value",
          choices = character(0),
          selected = character(0),
          server = TRUE
        )
      } else {
        result_stamp("kallisto")
        df <- read_kallisto_abundance(input$kallisto_sample)
        req(!is.null(df))
        vals <- sort(unique(df[[input$kallisto_sample_filter_col]]))
        vals <- vals[!is.na(vals) & nzchar(vals)]
        updateSelectizeInput(
          session,
          "kallisto_sample_filter_value",
          choices = vals,
          selected = character(0),
          server = TRUE
        )
      }
    })

    observe({
      req(identical(input$main_tabs, "Counts"))
      req(identical(input$counts_subtab, "Kallisto"))
      req(identical(input$kallisto_view_mode, "matrix"))
      req(isTRUE(kallisto_table_loaded()))
      req(input$kallisto_filter_col)
      matrix_df <- get_kallisto_matrix()
      if (identical(input$kallisto_filter_col, "all") || is.null(matrix_df) || !(input$kallisto_filter_col %in% colnames(matrix_df))) {
        vals <- character(0)
      } else {
        vals <- sort(unique(as.character(matrix_df[[input$kallisto_filter_col]])))
        vals <- vals[!is.na(vals) & nzchar(vals)]
      }
      updateSelectizeInput(
        session,
        "kallisto_filter_value",
        choices = vals,
        selected = character(0),
        server = TRUE
      )
    })

    kallisto_table_df <- reactive({
      req(isTRUE(kallisto_table_loaded()))
      req(input$kallisto_view_mode)
      if (identical(input$kallisto_view_mode, "sample")) {
        req(input$kallisto_sample)
        result_stamp("kallisto")
        df <- read_kallisto_abundance(input$kallisto_sample)
        req(!is.null(df))
        show_df <- df[, c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype", "tpm"), drop = FALSE]
        colnames(show_df)[colnames(show_df) == "tpm"] <- input$kallisto_sample
        if (!identical(input$kallisto_sample_filter_col, "all") &&
            !is.null(input$kallisto_sample_filter_value) &&
            nzchar(trimws(input$kallisto_sample_filter_value))) {
          show_df <- show_df[
            tolower(show_df[[input$kallisto_sample_filter_col]]) == tolower(trimws(input$kallisto_sample_filter_value)),
            ,
            drop = FALSE
          ]
        }
        if (nrow(show_df) == 0) {
          show_df <- df[, c("gene_symbol", "transcript_name", "transcript_id", "gene_id", "biotype", "tpm"), drop = FALSE]
          colnames(show_df)[colnames(show_df) == "tpm"] <- input$kallisto_sample
        }
      } else {
        kallisto_matrix_df <- get_kallisto_matrix()
        req(!is.null(kallisto_matrix_df))
        if (identical(input$kallisto_filter_col, "all") || is.null(input$kallisto_filter_value) || !nzchar(trimws(input$kallisto_filter_value)) || !(input$kallisto_filter_col %in% colnames(kallisto_matrix_df))) {
          show_df <- kallisto_matrix_df
        } else {
          show_df <- kallisto_matrix_df[
            tolower(kallisto_matrix_df[[input$kallisto_filter_col]]) == tolower(trimws(input$kallisto_filter_value)),
            ,
            drop = FALSE
          ]
          if (nrow(show_df) == 0) {
            show_df <- kallisto_matrix_df
          }
        }
      }
      sort_df_by_col(show_df, colnames(show_df)[1], "asc")
    })

    observe({
      df <- kallisto_table_df()
      req(!is.null(df))
      updateSelectInput(
        session,
        "kallisto_sort_col",
        choices = colnames(df),
        selected = colnames(df)[1]
      )
    })

    if (DT_AVAILABLE) {
      output$kallisto_table <- DT::renderDT({
        if (!isTRUE(kallisto_table_loaded())) {
          return(simple_dt(data.frame(Message = "Click 'Load Kallisto table' to render this table.", stringsAsFactors = FALSE), page_length = 50, scroll_y = "140px"))
        }
        df <- kallisto_table_df()
        simple_dt(df, page_length = 50)
      }, server = FALSE)
    } else {
      output$kallisto_table <- renderTable({
        if (!isTRUE(kallisto_table_loaded())) return(data.frame(Message = "Click 'Load Kallisto table' to render this table.", stringsAsFactors = FALSE))
        format_numeric_commas(kallisto_table_df())
      }, striped = TRUE, bordered = TRUE, spacing = "s", rownames = FALSE)
    }
    output$download_kallisto_table <- downloadHandler(
      filename = function() download_filename(paste0("counts_kallisto_", value_or(input$kallisto_view_mode, "matrix"))),
      content = function(file) write_csv_download(safe_download_df(if (isTRUE(kallisto_table_loaded())) kallisto_table_df() else NULL), file)
    )
  } else {
    output$kallisto_convert_ui <- renderUI(NULL)
    output$kallisto_status_ui <- renderUI({
      status_box("Kallisto transcript abundance has not been generated yet.", "warning")
    })
    output$kallisto_table <- if (DT_AVAILABLE) DT::renderDT(NULL) else renderTable(NULL)
    output$download_kallisto_table <- downloadHandler(
      filename = function() download_filename("counts_kallisto_unavailable"),
      content = function(file) write_csv_download(safe_download_df(NULL), file)
    )
    observe({
      updateSelectizeInput(session, "kallisto_sample_filter_value", choices = character(0), selected = character(0), server = TRUE)
      updateSelectizeInput(session, "kallisto_filter_value", choices = character(0), selected = character(0), server = TRUE)
    })
  }
}

shinyApp(ui, server)
