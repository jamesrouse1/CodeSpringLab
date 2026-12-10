"""Input locations for the legacy bulk sequencing notebooks."""

import csv
import os
from pathlib import Path


DEFAULT_EXAMPLE_DATA_ROOT = "/grid/bsr/data/data/bsr_readable_data/example_data"
DATASETS = {
    "rna": ("rnaseq", "fastq", "manifest"),
    "atac": ("atacseq", "fastq_atac", "manifest_atac"),
    "chip": ("chipseq", "fastq_chip", "manifest_chip"),
}


def _readable_example(fastq_directory, manifest_directory):
    try:
        with (manifest_directory / "design_matrix.txt").open(newline="") as manifest:
            rows = list(csv.DictReader(manifest, delimiter="\t"))
        if not rows:
            return False
        for row in rows:
            for name in (row.get("filename") or "").split(","):
                name = name.strip()
                if not name or Path(name).name != name:
                    return False
                read = fastq_directory / name
                if not read.is_file() or not os.access(read, os.R_OK) or read.stat().st_size == 0:
                    return False
        return True
    except (OSError, UnicodeError, csv.Error):
        return False


def example_directory(assay, kind):
    """Return a FASTQ or design directory from one consistent example dataset."""
    shared_name, bundled_fastq, bundled_manifest = DATASETS[assay]
    shared = Path(os.environ.get("CSL_EXAMPLE_DATA_ROOT") or DEFAULT_EXAMPLE_DATA_ROOT).expanduser() / shared_name
    paths = {"fastq": shared / "fastq", "manifest": shared / "manifest"}
    if not _readable_example(paths["fastq"], paths["manifest"]):
        test_directory = Path(__file__).resolve().parent / "test"
        fallback = {"fastq": test_directory / bundled_fastq, "manifest": test_directory / bundled_manifest}
        if _readable_example(fallback["fastq"], fallback["manifest"]):
            paths = fallback
    return str(paths[kind].resolve()) + os.sep
