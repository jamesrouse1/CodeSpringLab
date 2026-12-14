#!/usr/bin/env python3
"""Run the complete Scanpy workflow on two small filtered 10x matrices."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import gzip
import h5py
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


repo = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
pipeline = repo / "scripts_DoNotTouch" / "singleCellRNAseq" / "scrna_pipeline_scanpy.py"
assert pipeline.exists()
work = Path(tempfile.mkdtemp(prefix="codespring-scrna-scanpy-"))


def write_10x(sample_id: str, batch_shift: int) -> Path:
    path = work / sample_id
    path.mkdir()
    rng = np.random.default_rng(42 + batch_shift)
    counts = rng.poisson(0.8, size=(300, 120))
    counts[0:20, 0:60] += rng.poisson(2, size=(20, 60))
    counts[20:40, 60:120] += rng.poisson(2, size=(20, 60))
    counts[40:70, :] += batch_shift
    counts = np.vstack([counts, np.full(120, 40)])
    with gzip.open(path / "matrix.mtx.gz", "wb") as stream:
        mmwrite(stream, sparse.coo_matrix(counts))
    genes = [f"Gene{i}" for i in range(296)] + ["MT-Co1", "MT-Co2", "Rpl1", "Rps1"]
    types = ["Gene Expression"] * 300 + ["Antibody Capture"]
    genes.append("Antibody1")
    barcodes = [f"BC{i}-1" for i in range(120)]
    if batch_shift:
        h5_path = path / "filtered_feature_bc_matrix.h5"
        csc = sparse.csc_matrix(counts, dtype=np.int32)
        with h5py.File(h5_path, "w") as handle:
            group = handle.create_group("matrix")
            for name in ("data", "indices", "indptr", "shape"):
                group[name] = getattr(csc, name)
            group["barcodes"] = np.asarray(barcodes, dtype="S")
            for name, values in {"name": genes, "id": genes, "feature_type": types, "genome": ["GRCh38"] * len(genes)}.items():
                group["features/" + name] = np.asarray(values, dtype="S")
        return h5_path
    pd.DataFrame({0: [f"ENSG{i}" for i in range(len(genes))], 1: genes, 2: types}).to_csv(path / "features.tsv", sep="\t", header=False, index=False)
    pd.Series([f"BC{i}-1" for i in range(120)]).to_csv(path / "barcodes.tsv", sep="\t", header=False, index=False)
    return path


try:
    paths = [write_10x("sample_A", 0), write_10x("sample_B", 1)]
    manifest = pd.DataFrame({
        "sample_id": ["sample_A", "sample_B"],
        "capture_id": ["capture_1", "capture_1"],
        "input_path": [str(path) for path in paths],
        "condition": ["control", "treated"],
        "technical_batch": ["run_1", "run_2"],
    })
    manifest_path = work / "samples.tsv"
    manifest.to_csv(manifest_path, sep="\t", index=False)
    params = {
        "normalization": "lognormalize", "integration": "harmony", "batch_column": "technical_batch",
        "cluster_resolution": "0.4", "min_features": "10", "min_counts": "0", "max_features": "0",
        "max_percent_mt": "100", "n_pcs": "10", "min_cells_per_gene": "1", "doublet_method": "none",
        "doublet_rate": "0", "remove_doublets": "false", "seed": "1234",
        "harmony_theta": "2", "harmony_lambda": "1", "harmony_max_iter": "20",
    }
    params_path = work / "params.tsv"
    pd.DataFrame({"key": list(params), "value": list(params.values())}).to_csv(params_path, sep="\t", index=False)
    out = work / "output"
    subprocess.run([sys.executable, str(pipeline), str(manifest_path), str(out), str(params_path), "all"], check=True)
    expected = [
        "_COMPLETE", "_STAGE_PREPROCESS_COMPLETE", "_STAGE_CLUSTER_COMPLETE",
        "figures/02_preintegration_umap_sample.png", "figures/02_preintegration_umap_batch.png",
        "tables/preintegration_umap_coordinates.tsv", "tables/umap_coordinates.tsv",
        "objects/processed_scanpy.h5ad",
    ]
    assert all((out / item).exists() for item in expected)
    pre = pd.read_csv(out / "tables/preintegration_umap_coordinates.tsv", sep="\t")
    final = pd.read_csv(out / "tables/umap_coordinates.tsv", sep="\t")
    assert len(pre) == len(final) == 240
    assert {"sample_id", "condition", "technical_batch"}.issubset(pre.columns)
    doublets = pd.read_csv(out / "tables/doublet_summary_by_capture.tsv", sep="\t")
    assert len(doublets) == 1 and doublets.loc[0, "capture_id"] == "capture_1"
    saved = ad.read_h5ad(out / "objects/processed_scanpy.h5ad")
    record = pd.read_csv(out / "tables/cluster_methods.tsv", sep="\t").iloc[0]
    assert record.engine == "Scanpy" and record.engine_version and record.normalization == "lognormalize"
    assert record.integration == "harmony" and record.batch_key == "technical_batch" and record.algorithm == "Leiden"
    assert record.n_features == saved.var["highly_variable"].sum() and record.graph_dimensions == 10
    assert record.n_neighbors == saved.uns["neighbors"]["params"]["n_neighbors"] and record.resolution == 0.4
    assert "Antibody1" not in saved.raw.var_names
    # The source contains normalized .raw, genuine counts in X, and prior
    # clusters. Inspection should also produce a usable continuation object.
    source = ad.AnnData(X=sparse.csr_matrix(np.full((20, 15), 2), dtype=np.float32))
    source.obs["leiden"] = pd.Categorical(["a", "b"] * 10)
    source.obs["condition"] = ["control", "treated"] * 10
    source.obs["sample_id"] = ["donor_1", "donor_2"] * 10
    source.obsm["umap"] = np.random.default_rng(12).normal(size=(20, 2))
    normalized = source.copy()
    normalized.X.data[:] = np.log1p(2.0)
    source.raw = normalized
    h5ad = work / "processed.h5ad"
    source.write_h5ad(h5ad)
    pd.DataFrame([{"sample_id": "pooled", "input_path": h5ad, "condition": ""}]).to_csv(manifest_path, sep="\t", index=False)
    inspect = work / "inspect"
    subprocess.run([sys.executable, str(pipeline), str(manifest_path), str(inspect), str(params_path), "inspect"], check=True)
    detected = pd.read_csv(inspect / "tables/input_processing_detected.tsv", sep="\t")
    assert detected.loc[0, "raw_count_source"] == "X"
    resumed = ad.read_h5ad(inspect / "objects/processed_scanpy.h5ad")
    exported = pd.read_csv(inspect / "tables/input_umap_coordinates.tsv", sep="\t")
    assert list(exported.cell) == list(resumed.obs_names)
    np.testing.assert_allclose(exported[["UMAP_1", "UMAP_2"]], source.obsm["umap"])
    assert (inspect / "tables/dashboard_all_genes.tsv").is_file()
    assert np.all(resumed.layers["counts"].data == 2)
    assert np.allclose(resumed.raw.X.data, np.log1p(1e4 / 15))
    assert set(resumed.obs.condition) == {"control", "treated"}
    assert set(resumed.obs.input_sample_id) == {"donor_1", "donor_2"}
    # A normalized X is valid only when a separate unnormalized count source exists.
    sys.path.insert(0, str(pipeline.parent))
    from scrna_pipeline_scanpy import read_one
    row = next(pd.read_csv(manifest_path, sep="\t", keep_default_na=False).itertuples(index=False))
    raw_counts = source.X.copy()
    source.X = normalized.X.copy()
    source.layers["raw_counts"] = raw_counts
    source.write_h5ad(h5ad)
    loaded, status = read_one(row, inspect / "figures")
    assert status["raw_count_source"] == "layers['raw_counts']"
    np.testing.assert_array_equal(loaded.X.toarray(), raw_counts.toarray())
    del source.layers["raw_counts"]
    source.write_h5ad(h5ad)
    try:
        read_one(row, inspect / "figures")
    except SystemExit as error:
        assert "raw integer-like counts" in str(error)
    else:
        raise AssertionError("Normalized-only input was accepted as counts")
    print("MULTI_MATRIX_SCANPY_HARMONY_AND_H5AD_OK")
finally:
    shutil.rmtree(work, ignore_errors=True)
