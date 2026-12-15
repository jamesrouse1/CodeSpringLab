# Exercise both workshop layouts through the summary submission wrapper.
repo <- normalizePath(commandArgs(TRUE)[[1]])
scripts <- file.path(repo, "scripts_DoNotTouch", "CUTRUN")
work <- tempfile("summary test with spaces ")
dir.create(work)
work <- normalizePath(work)
put <- function(path, lines) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path)
}
read <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
run <- function(data, kind, backend = character(), success = TRUE) {
  out <- file.path(data, "cutrun_summaries")
  cmd <- 'module(){ :; }; export -f module; bash "$@"'
  args <- c(file.path(scripts, "qsub_cutrun_project_summary.sh"), file.path(scripts, "cutrun_project_summary.R"),
    data, out, kind, file.path(scripts, "cutrun_project_summary.sh"), backend)
  log <- suppressWarnings(system2("bash", c("-c", shQuote(cmd), "sh", shQuote(args)), stdout = TRUE, stderr = TRUE))
  if (success && !is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
  if (!success) stopifnot(!is.null(attr(log, "status")))
  if (success) stopifnot(file.exists(file.path(out, paste0(kind, "_summary_COMPLETE"))))
  out
}
for (cell in c("K562", "NC1015")) {
  data <- file.path(work, cell)
  nf <- file.path(data, "nfcore_cutandrun")
  peaks <- file.path(nf, "results", "03_peak_calling")
  cond <- if (cell == "K562") rep("Untreated", 4) else rep(c("DMSO", "Taz"), each = 2)
  marks <- if (cell == "K562") rep(c("H3K4me3", "H3K27me3"), each = 2) else rep("H3K27me3", 4)
  replicates <- rep(1:2, 2)
  group <- paste(cell, marks, cond, sep = "_")
  ids <- paste0("target__", group, "_R", replicates)
  sample_groups <- if (cell == "K562") paste(cell, marks, sep = "_") else group
  samples <- paste0(sample_groups, "_rep", replicates)
  controls <- paste0(cell, "_IgG_", cond, "_rep", replicates)
  control_groups <- paste("control", paste(cell, "IgG", cond, sep = "_"), sep = "__")
  mapping <- data.frame(codespring_sample = c(samples, controls), nfcore_group = c(paste0("target__", group), control_groups),
    replicate = c(replicates, replicates), role = rep(c("target", "control"), each = 4), control_sample = c(controls, rep("", 4)))
  path <- file.path(nf, ".codespring", "sample_mapping.tsv"); dir.create(dirname(path), recursive = TRUE)
  write.table(rbind(mapping, mapping[1,]), path, sep = "\t", quote = FALSE, row.names = FALSE)
  design <- file.path(data, "manifest", "design_matrix.txt"); dir.create(dirname(design))
  write.table(data.frame(sample = samples, cell_type = cell, mark = marks, condition = cond), design, sep = "\t", row.names = FALSE, quote = FALSE)
  out <- run(data, "peak_calling", "nfcore", success = FALSE)
  stopifnot(!file.exists(file.path(out, "peak_calling_summary_COMPLETE")))
  called <- file.path(peaks, "04_called_peaks")
  seacr <- file.path(called, "seacr", paste0(ids, ".seacr.peaks.stringent.bed"))
  macs <- file.path(called, "macs2", paste0(ids, ".macs2_peaks.narrowPeak"))
  bed <- "chr1\t20\t40"
  for (i in seq_along(ids)) { put(seacr[i], rep(bed, i)); put(macs[i], rep(bed, 4+i)) }
  put(file.path(called, "seacr", paste0(sub("_R1$", "_R10", ids[1]), ".seacr.peaks.stringent.bed")), rep(bed, 31))
  put(file.path(called, "seacr", paste0(control_groups[1], "_R1.seacr.peaks.stringent.bed")), rep(bed, 31))
  put(sub("[.]macs2_peaks[.]narrowPeak$", ".macs2_summits.bed", macs[1]), rep(bed, 31))
  put(file.path(peaks, "05_consensus_peaks", basename(seacr[1])), rep(bed, 31))
  put(file.path(data,"macs2","native","native_macs2_summary.txt"), "peak_count\t999")
  out <- run(data, "peak_calling", "nfcore")
  summary <- read(file.path(out,"peak_calling_summary.tsv")); by_caller <- read(file.path(out,"peak_calling_by_caller.tsv"))
  stopifnot(identical(summary$Sample, samples), identical(summary$Condition, cond),
    identical(summary[["Peaks: SEACR stringent"]], 1:4), identical(summary[["Peaks: MACS2 narrow"]], 5:8),
    NROW(by_caller) == 8, setequal(by_caller[["Peak file"]], c(seacr, macs)))
  if (cell == "NC1015") {
    tracks <- file.path(peaks, "03_bed_to_bigwig", paste0(ids, ".bigWig"))
    for (i in 1:3) put(tracks[i], "published track")
    diff <- file.path(data, "cutrun_diffbind", "nfcore_seacr_stringent__NC1015__H3K27me3__Taz_vs_DMSO")
    put(file.path(diff, "cutrun_diffbind_summary.tsv"), c("comparison\treference\tstatus", "Taz\tDMSO\tComplete"))
    sheet <- data.frame(SampleID = samples, Condition = cond, Replicate = replicates, Peaks = seacr,
      bamReads = file.path(nf, "results", "02_alignment", "bowtie2", "target", paste0(ids, ".bam")))
    write.table(sheet, file.path(diff, "diffbind_sample_sheet.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    out <- run(data, "differential", "nfcore")
    diff_tab <- read(file.path(out, "differential_peak_comparison_summary.tsv"))
    columns <- paste0(cond, " rep", replicates, " ", samples, " | nf-core BigWig")
    stopifnot(diff_tab$Comparison == "Taz vs DMSO", !any(grepl("CPM BigWig|spike-in BigWig", names(diff_tab))),
      identical(as.character(unlist(diff_tab[1, columns[1:3]],use.names=FALSE)),tracks[1:3]),is.na(diff_tab[[columns[4]]]))
  }
}
# Existing qsub callers omit the backend and retain native output discovery.
native <- file.path(work, "native"); dir.create(native)
put(file.path(native, "seacr", "non_stringent", "S1", "S1_seacr_summary.txt"), c("peak_count\t7","stringency\tstringent"))
out <- run(native, "peak_calling")
stopifnot(read(file.path(out, "peak_calling_summary.tsv"))[["Peaks: SEACR non_stringent"]] == 7)
unlink(work,recursive=TRUE)
cat("Native and nf-core peak summaries, sample metadata, exact replicate matching and published differential tracks passed.\n")
