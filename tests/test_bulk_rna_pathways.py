"""Regression test for signed pathway enrichment using a local GMT."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts_DoNotTouch"))
from bulkRNAseq import gseapy_wald_pathways


def test_signed_pathways():
    with TemporaryDirectory() as folder:
        root = Path(folder)
        genes = ["GENE{}".format(i) for i in range(120)]
        table = pd.DataFrame({"stat": range(-60, 60), "pvalue": 0.5}, index=genes)
        table_path = root / "DEG_Treated_vs_Control(ref).txt"
        table.to_csv(table_path, sep="\t")
        library = root / "sets.gmt"
        library.write_text("Low\tfixture\t" + "\t".join(genes[:25]) +
                           "\nHigh\tfixture\t" + "\t".join(genes[-25:]) + "\n")
        output = root / "enrichment"
        output.mkdir()
        args = (str(library), "human", "auto", str(root), str(output), "Control", "Treated")
        report = gseapy_wald_pathways(*args).set_index("Term")
        assert report.loc["High", "NES"] > 0 > report.loc["Low", "NES"]
        assert (report["FDR q-val"] < .05).all()
        methods = pd.read_table(output / "report.gseapy.sets.gmt.csv.methods.tsv").iloc[0]
        assert (methods.min_size, methods.max_size, methods.permutation_num, methods.seed) == (15, 500, 1000, 8)
        assert methods.comparison == "Treated" and methods.reference == "Control"
        table.drop(columns="stat").to_csv(table_path, sep="\t")
        try:
            gseapy_wald_pathways(*args)
        except ValueError as error:
            assert "Re-run DESeq2" in str(error)
        else:
            raise AssertionError("A legacy table without a Wald statistic was accepted")


if __name__ == "__main__":
    test_signed_pathways()
    print("Signed pathway and legacy-input checks passed.")
