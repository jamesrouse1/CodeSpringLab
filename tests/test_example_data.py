import gzip
import os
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

    def test_shared_examples_and_bundled_fallback_use_matching_design(self):
        with tempfile.TemporaryDirectory() as root:
            lab = Path(root) / "lab"
            shared = Path(root) / "shared"
            with patch.object(example_data, "__file__", str(lab / "example_data.py")), patch.dict(
                os.environ, {"CSL_EXAMPLE_DATA_ROOT": str(shared)}
            ):
                for assay, (directory, bundled_fastq, bundled_manifest) in example_data.DATASETS.items():
                    with self.subTest(assay=assay):
                        names = ["sample_R1.fastq.gz"] if assay == "chip" else [
                            "sample_R1.fastq.gz", "sample_R2.fastq.gz"
                        ]
                        fallback = {"fastq": lab / "test" / bundled_fastq, "manifest": lab / "test" / bundled_manifest}
                        preferred = {"fastq": shared / directory / "fastq", "manifest": shared / directory / "manifest"}
                        write_example(fallback["fastq"], fallback["manifest"], names)
                        self.assert_locations(assay, fallback)
                        write_example(preferred["fastq"], preferred["manifest"], names)
                        self.assert_locations(assay, preferred)
                        (preferred["fastq"] / names[-1]).unlink()
                        self.assert_locations(assay, fallback)

    def assert_locations(self, assay, paths):
        for kind, directory in paths.items():
            self.assertEqual(example_data.example_directory(assay, kind), str(directory.resolve()) + os.sep)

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
