#!/usr/bin/env bash
set -Eeuo pipefail

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"

while IFS= read -r script; do
  bash -n "$script"
done < <(find "$repo_root/scripts_DoNotTouch" "$repo_root/tests" -type f -name '*.sh' -print)

python3 - "$repo_root" <<'PY'
import ast
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
for path in sorted((root / "scripts_DoNotTouch").rglob("*.py")):
    ast.parse(path.read_text(), filename=str(path))
PY

PYTHONDONTWRITEBYTECODE=1 python3 "$repo_root/tests/test_example_data.py"

# The CSHL module initializer reads optional shell variables such as
# `enable_lmod`. Every runner that sources it must temporarily relax nounset so
# jobs behave consistently for users with different login environments.
python3 - "$repo_root" <<'PY'
import pathlib
import sys

root = pathlib.Path(sys.argv[1]) / "scripts_DoNotTouch"
unprotected = []
for path in sorted(root.rglob("*.sh")):
    lines = path.read_text(errors="replace").splitlines()
    for index, line in enumerate(lines):
        if 'source "$module_init"' not in line:
            continue
        before = "\n".join(lines[max(0, index - 4):index])
        after = "\n".join(lines[index + 1:index + 4])
        if "set +u" not in before or "set -u" not in after:
            unprotected.append(f"{path.relative_to(root)}:{index + 1}")
if unprotected:
    raise SystemExit(
        "Module initialization must be wrapped by set +u / set -u:\n"
        + "\n".join(unprotected)
    )
PY

Rscript -e 'root <- commandArgs(TRUE)[1]; files <- list.files(file.path(root, "scripts_DoNotTouch"), pattern="[.][Rr]$", recursive=TRUE, full.names=TRUE); for (file in files) parse(file=file)' "$repo_root"
Rscript "$repo_root/tests/smoke_test_completed_rnaseq_comparisons.R" "$repo_root"
Rscript "$repo_root/tests/smoke_test_live_rnaseq_results.R" "$repo_root"

grep -Fq 'pca_differential_peaks.png' "$repo_root/scripts_DoNotTouch/DiffBind/cutrun_diffbind.R"
grep -Fq 'dba.plotPCA(db, contrast = 1L' "$repo_root/scripts_DoNotTouch/DiffBind/cutrun_diffbind.R"
grep -Fq 'all_differential_peaks.bed' "$repo_root/scripts_DoNotTouch/DiffBind/cutrun_diffbind.R"
grep -Fq 'completed_deseq_comparisons <- function()' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'completed_gsea_comparisons <- function()' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'choices = completed_deseq_columns' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'choices = completed_gsea_columns' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'completed_controls(completed_deseq_catalog' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'completed_controls(completed_gsea_catalog' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'configured_species, "maize"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'maize_nc350_nam1' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'maize_w22_nrgene2' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'optional_quantifiers_enabled' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'uiOutput("rna_overview_sample_progress_ui")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'div(class = "metric-card tone-blue", span("Disk space")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
if grep -Fq 'table_widget("rna_overview_design")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"; then
  echo "RNA-seq Overview must not display the design matrix" >&2
  exit 1
fi
if grep -Fq 'table_widget("rna_overview_status")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"; then
  echo "RNA-seq Overview must use the live sample progress matrix instead of the old pipeline-status table" >&2
  exit 1
fi
grep -Fq 'actionButton("refresh_rna_results", "Refresh results"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq '"Variance-stabilized counts"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'PCA requires the counts from a completed DESeq2 run.' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
if grep -Fq '"featureCounts count matrix" = "counts"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"; then
  echo "RNA-seq PCA must not offer raw featureCounts values" >&2
  exit 1
fi
grep -Fq 'selectInput("rna_file_tool", "Tool"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'uiOutput("rna_file_sample_ui")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'File = basename(absolute)' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'c("Tool", "Sample", "File", "Size", "Modified")' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'downloadButton("download_selected_rna_file"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'class=\"btn btn-primary btn-xs download-result-file\"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'class=\"btn btn-danger btn-xs delete-result-file\"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'validated_rna_result_file <- function' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'actionButton("confirm_delete_rna_file", "Delete file"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'tags$p(tags$strong("This cannot be undone."))' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'div(class = "rna-files-table-shell", table_widget("rna_files_table"))' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq '.rna-files-table-shell .dataTables_scrollBody' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
grep -Fq 'selectInput("rna_file_kind", "File type"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"
if grep -Fq 'selectInput("rna_file_category"' "$repo_root/scripts_DoNotTouch/Shiny/app_server.R"; then
  echo "RNA file browsing must use the tool filter rather than the old category filter" >&2
  exit 1
fi

# Automatic Seurat integration must remain on the scalable PCA/Harmony path.
# Anchor integration can exceed Matrix's 32-bit sparse-index ceiling on large
# multi-sample datasets even when sufficient RAM is available.
test "$(grep -Fc 'if (identical(integration, "auto")) integration <- if (length(unique(batch_values[nzchar(batch_values)])) > 1L) "harmony" else "none"' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R")" -eq 2
grep -Fq 'batch_column = get("batch_column", "sample_id")' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'reference_file = get("reference_file", "")' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'FindTransferAnchors(' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'reference_transfer_per_cell__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'run_umap_with_allocated_threads <- function' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
test "$(grep -Fc 'run_umap_with_allocated_threads(' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R")" -eq 2
grep -Fq '#SBATCH --cpus-per-task=8' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_scrna_pipeline.sh"
grep -Fq '#SBATCH --mem=64G' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_scrna_pipeline.sh"
grep -Fq 'export NUMBA_NUM_THREADS="$OMP_NUM_THREADS"' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_scrna_pipeline.sh"
grep -Fq 'extract_seurat_marker_expression.R' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_object_query.sh"
grep -Fq 'extract_h5ad_marker_expression.py' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_object_query.sh"
grep -Fq 'module load singularity/3.6.3' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_object_query.sh"
grep -Fq '#SBATCH --cpus-per-task=20' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_cellranger_count.sh"
grep -Fq 'export CELLRANGER_LOCALMEM_GB=$((allocated_mem_gb - 6))' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_cellranger_count.sh"
test "$(grep -Fc 'write_interactive_metadata_tables(obj)' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R")" -ge 2
grep -Fq '"batch_column": get("batch_column", "sample_id")' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'marker_species = tolower(get("marker_species", "auto"))' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq '"marker_species": get("marker_species", "auto").lower()' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'signature_species = tolower(get("signature_species", "auto"))' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq '"signature_species": get("signature_species", "auto").lower()' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'auto_case_match' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'auto_case_match' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'qc_preset = tolower(get("qc_preset", ""))' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq '"qc_preset": get("qc_preset", "").lower()' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'Seurat PBMC 3K tutorial cutoffs' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'Seurat PBMC 3K tutorial cutoffs' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'label = paste0("minimum = ", params$min_features)' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'label = paste0("maximum = ", params$max_percent_mt, "%")' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'linewidth = 0.95' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'gene_axis_from_zero=p["qc_preset"] == "pbmc3k"' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'tutorial_cutoff_labels=tutorial_qc' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq '07_marker_annotation_dotplot_by_%s.png' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq '07_marker_annotation_dotplot_by_{' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'shared_group_count' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'shared_group_count' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'panels = [source_clusters]' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq '08_cluster_marker_heatmap.png' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'pathway_de_file' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pathway_fgsea.R"
grep -Fq 'signed -log10(raw P)' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pathway_fgsea.R"

python3 - "$repo_root" <<'PY'
import csv
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
manifest = root / "scripts_DoNotTouch/test/manifest_atac/design_matrix.txt"
with manifest.open(newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

required = {"sample", "condition", "replicate", "filename"}
if not rows or not required.issubset(rows[0]):
    raise SystemExit("ATAC example manifest is missing required sample metadata columns")

samples = [row["sample"].strip() for row in rows]
if any(not sample for sample in samples) or len(samples) != len(set(samples)):
    raise SystemExit("ATAC example sample identifiers must be non-empty and unique")

condition_counts = {}
for row in rows:
    condition = row["condition"].strip()
    replicate = row["replicate"].strip()
    if not condition or not replicate:
        raise SystemExit("ATAC example condition and replicate values must be non-empty")
    condition_counts[condition] = condition_counts.get(condition, 0) + 1
    files = [item.strip() for item in row["filename"].split(",") if item.strip()]
    if len(set(files)) != 2 or len(files) != 2 or any(
        pathlib.Path(item).name != item or not item.endswith(".fastq.gz") for item in files
    ):
        raise SystemExit(f"ATAC example design lacks two FASTQ filenames for {row['sample']}")

if len(condition_counts) < 2 or any(count < 2 for count in condition_counts.values()):
    raise SystemExit("ATAC example needs at least two replicates in each comparison condition")
PY

python3 - "$repo_root" <<'PY'
import csv
import pathlib
import sys

root = pathlib.Path(sys.argv[1])
manifest = root / "scripts_DoNotTouch/test/manifest_chip/design_matrix.txt"
with manifest.open(newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

targets = [row for row in rows if row["reference"].strip().lower() == "chip"]
inputs = [row for row in rows if row["reference"].strip().lower() == "input"]
if len(targets) != 4 or len(inputs) != 1:
    raise SystemExit("ChIP example must contain four ChIP libraries and one shared input library")
shared_input = inputs[0]["sample"].strip()
if not shared_input or any(row["control_sample"].strip() != shared_input for row in targets):
    raise SystemExit("Every ChIP example target must reference the one shared input library")
files = [row["filename"].strip() for row in rows]
if len(set(files)) != len(files) or any(
    pathlib.Path(item).name != item or not item.endswith(".fastq.gz") for item in files
):
    raise SystemExit("ChIP example design must specify one unique FASTQ filename per sample")
PY

grep -Fq 'volcano__cell_level_Wilcoxon__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'heatmap__cell_level_Wilcoxon__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'volcano__cell_level_Wilcoxon__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'heatmap__cell_level_Wilcoxon__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'volcano__pseudobulk_DESeq2__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pseudobulk_deseq2.R"
grep -Fq 'heatmap__pseudobulk_DESeq2__' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pseudobulk_deseq2.R"
grep -Fq 'compact_group_key' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'strwrap(' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_seurat.R"
grep -Fq 'compact_group_key' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"
grep -Fq 'textwrap.fill' "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py"

echo "Shell, Python, and R source syntax checks passed."
