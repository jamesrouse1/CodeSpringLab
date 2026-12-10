import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts_DoNotTouch"))
import example_data
import stage_shared_examples


def write_example(fastq, manifest, names):
    fastq.mkdir(parents=True)
    manifest.mkdir(parents=True)
    (manifest / "design_matrix.txt").write_text("sample\tfilename\nsample\t{}\n".format(",".join(names)))
    for name in names:
        with gzip.open(fastq / name, "wt") as reads:
            reads.write("@sample\nA\n+\nI\n")


class ExampleDataTest(unittest.TestCase):
    def test_notebooks_and_publisher_default_to_the_shared_folder(self):
        root = Path("/grid/bsr/data/data/bsr_readable_data/example_data")
        self.assertEqual(Path(example_data.DEFAULT_EXAMPLE_DATA_ROOT), root)
        self.assertEqual(stage_shared_examples.DEFAULT_ROOT, root)

    def test_shared_examples_require_all_manifest_reads(self):
        with tempfile.TemporaryDirectory() as root:
            shared = Path(root) / "shared"
            with patch.dict(os.environ, {"CSL_EXAMPLE_DATA_ROOT": str(shared)}):
                for assay, (directory, reads_per_sample) in example_data.DATASETS.items():
                    with self.subTest(assay=assay):
                        fastq = shared / directory / "fastq"
                        manifest = shared / directory / "manifest"
                        names = [f"sample_R{read}.fastq.gz" for read in range(1, reads_per_sample + 1)]
                        self.assertIsNone(example_data.example_directory(assay, "fastq"))
                        write_example(fastq, manifest, names)
                        self.assertEqual(example_data.example_directory(assay, "fastq"), str(fastq.resolve()) + os.sep)
                        self.assertEqual(example_data.example_directory(assay, "manifest"), str(manifest.resolve()) + os.sep)
                        (fastq / names[-1]).unlink()
                        self.assertIsNone(example_data.example_directory(assay, "fastq"))
                        self.assertIsNone(example_data.example_directory(assay, "manifest"))

    def test_paired_example_rejects_a_single_listed_read(self):
        with tempfile.TemporaryDirectory() as root, patch.dict(os.environ, {"CSL_EXAMPLE_DATA_ROOT": root}):
            example = Path(root) / "rnaseq"
            write_example(example / "fastq", example / "manifest", ["sample_R1.fastq.gz"])
            self.assertIsNone(example_data.example_directory("rna", "fastq"))

    def test_bulk_publishing_requires_an_explicit_source_but_can_verify_without_one(self):
        with tempfile.TemporaryDirectory() as root:
            shared = Path(root) / "shared"
            shared.mkdir()
            source = Path(root) / "test"
            write_example(source / "fastq", source / "manifest", ["sample_R1.fastq.gz", "sample_R2.fastq.gz"])
            command = [sys.executable, stage_shared_examples.__file__, "--root", str(shared), "--datasets", "rnaseq"]
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("requires --source-root", result.stderr)
            subprocess.run(command + ["--source-root", str(source)], capture_output=True, check=True)
            result = subprocess.run(command + ["--verify-only"], capture_output=True, text=True, check=True)
            self.assertIn(f"Verified {shared / 'rnaseq'}", result.stdout)

    def test_publication_preserves_sources_and_refuses_different_data(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "source"
            shared = root / "shared"
            shared.mkdir()
            filename = "sample_R1.fastq.gz"
            write_example(source / "fastq", source / "manifest", [filename])
            sources = stage_shared_examples.bulk_files(source / "fastq", source / "manifest/design_matrix.txt")
            destination = shared / "rnaseq"
            stage_shared_examples.publish_dataset(shared, "rnaseq", sources)
            published = destination / "fastq" / filename
            original = sources[f"fastq/{filename}"]
            self.assertEqual(published.read_bytes(), original.read_bytes())
            self.assertEqual(published.stat().st_mode & 0o777, 0o644)
            self.assertEqual(published.parent.stat().st_mode & 0o777, 0o755)
            stage_shared_examples.publish_dataset(shared, "rnaseq", sources)
            original.write_bytes(b"different")
            with self.assertRaisesRegex(ValueError, "differs from the source"):
                stage_shared_examples.publish_dataset(shared, "rnaseq", sources)
            self.assertNotEqual(published.read_bytes(), original.read_bytes())
            published.write_bytes(b"damaged")
            with self.assertRaisesRegex(ValueError, "Checksum verification failed"):
                stage_shared_examples.verify_dataset("rnaseq", destination)


if __name__ == "__main__":
    unittest.main()
