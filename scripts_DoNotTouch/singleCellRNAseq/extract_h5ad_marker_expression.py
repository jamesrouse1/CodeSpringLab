#!/usr/bin/env python3
"""Extract one normalized gene-expression vector from a Scanpy H5AD object."""
import argparse
from pathlib import Path
from tempfile import NamedTemporaryFile

import anndata
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("h5ad")
    parser.add_argument("gene")
    parser.add_argument("output")
    parser.add_argument("object_version", nargs="?", default="")
    args = parser.parse_args()
    def check_version():
        if args.object_version:
            info = Path(args.h5ad).stat()
            version = f"{info.st_size}:{info.st_mtime:.6f}:{info.st_ctime:.6f}"
            if version != args.object_version:
                raise SystemExit("The checkpoint changed. Select the marker again to use the new object.")

    check_version()
    adata = anndata.read_h5ad(args.h5ad, backed="r")
    if adata.raw is None:
        raise SystemExit("This H5AD has no normalized raw expression layer.")
    genes = pd.Index(adata.raw.var_names.astype(str))
    index = genes.get_indexer([args.gene])[0]
    if index < 0:
        raise SystemExit(f"Gene not found in normalized raw expression: {args.gene}")
    values = adata.raw.X[:, index]
    if hasattr(values, "toarray"):
        values = values.toarray()
    values = np.asarray(values).reshape(-1)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, prefix=".marker-", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        pd.DataFrame({"cell": adata.obs_names.astype(str), "expression": values}).to_csv(
            temporary, sep="\t", index=False, compression="gzip"
        )
        check_version()
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
