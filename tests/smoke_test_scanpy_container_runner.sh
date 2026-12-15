#!/usr/bin/env bash
set -Eeuo pipefail

repo_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
runner="$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline.sh"
work="$(mktemp -d "${TMPDIR:-/tmp}/codespring-scanpy-container.XXXXXX")"
trap 'rm -rf "$work"' EXIT

mkdir -p "$work/bin" "$work/inputs" "$work/output"
printf 'placeholder container image\n' > "$work/codespring-scanpy_1.0.0.sif"
printf 'sample_id\tinput_path\nexample\t%s\n' "$work/inputs/example.h5ad" > "$work/samples.tsv"
printf 'key\tvalue\nnormalization\tlognormalize\n' > "$work/params.tsv"
touch "$work/inputs/example.h5ad"

printf '%s\n' \
  '#!/usr/bin/env bash' \
  'set -Eeuo pipefail' \
  'printf "%s\\n" "$@" > "${CSL_TEST_SINGULARITY_LOG:?}"' \
  'exit 0' > "$work/bin/singularity"
chmod +x "$work/bin/singularity"

PATH="$work/bin:$PATH" CSL_TEST_SINGULARITY_LOG="$work/singularity_args.txt" \
  "$runner" scanpy "$work/samples.tsv" "$work/output" "$work/params.tsv" inspect "$work/codespring-scanpy_1.0.0.sif"

grep -Fxq 'exec' "$work/singularity_args.txt"
grep -Fxq -- '--cleanenv' "$work/singularity_args.txt"
grep -Fxq -- "--bind=$work/output" "$work/singularity_args.txt"
grep -Fxq "$work/codespring-scanpy_1.0.0.sif" "$work/singularity_args.txt"
grep -Fxq 'python' "$work/singularity_args.txt"
grep -Fxq "$repo_root/scripts_DoNotTouch/singleCellRNAseq/scrna_pipeline_scanpy.py" "$work/singularity_args.txt"

batch="$repo_root/scripts_DoNotTouch/singleCellRNAseq/qsub_scrna_pipeline.sh"
for stage in inspect qc; do
  touch "$work/output/_STAGE_PCA_PREVIEW_COMPLETE"
  bash "$batch" /usr/bin/true scanpy "$work/samples.tsv" "$work/output" "$work/params.tsv" "$stage"
  test ! -e "$work/output/_STAGE_PCA_PREVIEW_COMPLETE"
done

echo "Shared Scanpy container runner smoke test passed."
