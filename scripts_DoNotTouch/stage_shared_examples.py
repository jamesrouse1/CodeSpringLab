#!/usr/bin/env python3
"""Publish and check read-only CodeSpring example data on a shared filesystem."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import tempfile


DEFAULT_ROOT = Path("/grid/bsr/data/data/bsr_readable_data/example_data")
DEFAULT_PBMC3K = Path(
    "/grid/bsr/data/data/bsr_readable_data/references/scrna_example/pbmc3k/filtered_gene_bc_matrices/hg19"
)
BULK_SOURCES = {
    "rnaseq": ("fastq", "manifest"),
    "atacseq": ("fastq_atac", "manifest_atac"),
    "chipseq": ("fastq_chip", "manifest_chip"),
}
PBMC3K_MATRIX = Path("filtered_gene_bc_matrices/hg19")
DATASETS = (*BULK_SOURCES, "pbmc3k")
CHECKSUMS = "SHA256SUMS"


def bulk_files(read_dir, design):
    reads = {
        path.name: path for path in sorted(read_dir.iterdir())
        if path.is_file() and path.name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))
    }
    with design.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows or "filename" not in rows[0]:
        raise ValueError(f"No samples or filename column in {design}")
    for row in rows:
        filenames = (row.get("filename") or "").split(",")
        if any(filename.strip() not in reads for filename in filenames):
            raise ValueError(f"FASTQs for {row.get('sample')} do not resolve in {read_dir}")
    return {"manifest/design_matrix.txt": design, **{f"fastq/{name}": path for name, path in reads.items()}}


def pbmc3k_files(matrix_dir):
    files = {}
    for group in (("matrix.mtx",), ("barcodes.tsv",), ("genes.tsv", "features.tsv")):
        paths = [matrix_dir / (name + suffix) for name in group for suffix in ("", ".gz")]
        matches = [path for path in paths if path.is_file()]
        if not matches:
            raise ValueError(f"Missing {' or '.join(group)} in {matrix_dir}")
        files.update({str(PBMC3K_MATRIX / path.name): path for path in matches})
    return files


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def checksum_text(hashes):
    return "".join(f"{digest}  {name}\n" for name, digest in sorted(hashes.items()))


def verify_dataset(name, destination):
    if destination.is_symlink():
        raise ValueError(f"Shared dataset must be a directory in the examples root: {destination}")
    if name == "pbmc3k":
        files = pbmc3k_files(destination / PBMC3K_MATRIX)
    else:
        files = bulk_files(destination / "fastq", destination / "manifest/design_matrix.txt")
    hashes = {relative: sha256(path) for relative, path in files.items()}
    if (destination / CHECKSUMS).read_text(encoding="ascii") != checksum_text(hashes):
        raise ValueError(f"Checksum verification failed for {destination}")
    return hashes


def publish_dataset(root, name, sources):
    destination = root / name
    source_hashes = {relative: sha256(path) for relative, path in sources.items()}
    if destination.exists() or destination.is_symlink():
        if verify_dataset(name, destination) != source_hashes:
            raise ValueError(f"Existing dataset differs from the source: {destination}")
        print(f"Already published and verified {destination}")
        return

    with tempfile.TemporaryDirectory(prefix=f".{name}-", dir=root) as temporary:
        staged = Path(temporary) / name
        for relative, source in sources.items():
            if not source.stat().st_size:
                raise ValueError(f"Empty example input: {source}")
            target = staged / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
            target.chmod(0o644)
        inventory = staged / CHECKSUMS
        inventory.write_text(checksum_text(source_hashes), encoding="ascii")
        inventory.chmod(0o644)
        for directory, _, _ in os.walk(staged):
            Path(directory).chmod(0o755)
        verify_dataset(name, staged)
        if destination.exists() or destination.is_symlink():
            raise ValueError(f"Destination appeared during publication: {destination}")
        staged.rename(destination)
    print(f"Published and verified {destination}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(os.environ.get("CSL_EXAMPLE_DATA_ROOT") or DEFAULT_ROOT))
    parser.add_argument("--source-root", type=Path, help="Path to scripts_DoNotTouch/test from a checkout with the bulk FASTQs")
    parser.add_argument("--pbmc3k-source", type=Path, default=DEFAULT_PBMC3K)
    parser.add_argument("--datasets", choices=DATASETS, nargs="+", default=DATASETS)
    parser.add_argument("--verify-only", action="store_true", help="Check this account can read the published datasets")
    args = parser.parse_args()
    if not args.verify_only and args.source_root is None and any(name in BULK_SOURCES for name in args.datasets):
        parser.error("Publishing bulk examples requires --source-root with the FASTQs and design matrices. Use --verify-only to check published data.")
    root = args.root.expanduser()
    if not root.is_dir():
        parser.exit(1, f"Shared examples directory does not exist: {root}\n")

    try:
        for name in dict.fromkeys(args.datasets):
            if args.verify_only:
                verify_dataset(name, root / name)
                print(f"Verified {root / name}")
            elif name == "pbmc3k":
                publish_dataset(root, name, pbmc3k_files(args.pbmc3k_source.expanduser()))
            else:
                reads, manifest = BULK_SOURCES[name]
                source_root = args.source_root.expanduser()
                publish_dataset(root, name, bulk_files(source_root / reads, source_root / manifest / "design_matrix.txt"))
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
