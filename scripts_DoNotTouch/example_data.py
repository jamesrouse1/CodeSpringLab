"""Input locations for the legacy bulk sequencing notebooks."""

import csv
import os
from pathlib import Path


DEFAULT_EXAMPLE_DATA_ROOT = "/grid/bsr/data/data/bsr_readable_data/example_data"
DATASETS = {
    "rna": ("rnaseq", 2),
    "atac": ("atacseq", 2),
    "chip": ("chipseq", 1),
}


def _readable_example(fastq_directory, manifest_directory, reads_per_sample):
    try:
        with (manifest_directory / "design_matrix.txt").open(newline="") as manifest:
            rows = list(csv.DictReader(manifest, delimiter="\t"))
        if not rows:
            return False
        for row in rows:
            filenames = (row.get("filename") or "").split(",")
            reads = {name.strip() for name in filenames}
            if len(filenames) != reads_per_sample or len(reads) != reads_per_sample:
                return False
            for name in reads:
                if not name or Path(name).name != name:
                    return False
                read = fastq_directory / name
                if not read.is_file() or not os.access(read, os.R_OK) or read.stat().st_size == 0:
                    return False
        return True
    except (OSError, UnicodeError, csv.Error):
        return False


def example_directory(assay, kind):
    """Return a path only when the shared example design and reads are accessible."""
    shared_name, reads_per_sample = DATASETS[assay]
    shared = Path(os.environ.get("CSL_EXAMPLE_DATA_ROOT") or DEFAULT_EXAMPLE_DATA_ROOT).expanduser() / shared_name
    paths = {"fastq": shared / "fastq", "manifest": shared / "manifest"}
    path = paths[kind]
    if _readable_example(paths["fastq"], paths["manifest"], reads_per_sample):
        return str(path.resolve()) + os.sep
    return None


def show_example_directory(assay, kind):
    path = example_directory(assay, kind)
    if path is not None:
        print("To use the shared example dataset, enter:")
        print(path)
