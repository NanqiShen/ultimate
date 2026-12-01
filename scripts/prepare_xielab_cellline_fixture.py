"""Convert scMixology public 10x count and metadata archives to a small H5AD."""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


SOURCE_HASHES = {
    "sc_10x.count.csv.gz": "13e0b34091e5e81015852ee97575d12264603cabd2a48f53a4ac602f92edc7f4",
    "sc_10x.metadata.csv.gz": "ac2789479cb757d38c92beb642420710b6fe31f9da4c136eb1aca87fc0beb3f3",
}
SOURCE = "https://github.com/LuyiTian/sc_mixology/tree/master/data/csv"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--rscript", type=Path, required=True)
    args = parser.parse_args()
    for name, expected in SOURCE_HASHES.items():
        with (args.input_dir / name).open("rb") as handle:
            observed = hashlib.file_digest(handle, "sha256").hexdigest()
        if observed != expected:
            raise ValueError(f"scMixology source SHA-256 mismatch for {name}: {observed}")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    gene_file = args.output_dir / "gene_annotation.tsv"
    subprocess.run(
        [args.rscript, "-e", """
data(sysdata, package="copykat")
write.table(full.anno, commandArgs(TRUE)[1], sep="\t", quote=FALSE, row.names=FALSE)
""", gene_file], check=True,
    )

    meta = pd.read_csv(args.input_dir / "sc_10x.metadata.csv.gz", index_col=0)
    cell_lines = {"H1975", "H2228", "HCC827"}
    labels = meta.loc[
        ~meta.outliers & meta.demuxlet_cls.eq("SNG")
        & meta.cell_line.eq(meta.cell_line_demuxlet) & meta.cell_line.isin(cell_lines), "cell_line"
    ]
    if set(labels) != cell_lines:
        raise ValueError("Missing scMixology cell-line labels")
    selected = labels.groupby(labels, group_keys=False).sample(n=80, random_state=42).sort_index()
    counts = pd.read_csv(args.input_dir / "sc_10x.count.csv.gz", index_col=0)
    genes = pd.read_table(gene_file).dropna(subset=["hgnc_symbol"])
    genes = genes[genes.chromosome_name.astype(str).isin(map(str, range(1, 23)))]
    genes = genes.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    genes = genes.loc[counts.index.intersection(genes.index)].drop_duplicates("hgnc_symbol")
    if len(genes) < 8000:
        raise ValueError(f"Insufficient annotated autosomal genes: {len(genes)}")

    matrix = counts.loc[genes.index, selected.index].to_numpy()
    if not (np.isfinite(matrix).all() and (matrix >= 0).all() and (matrix == np.rint(matrix)).all()):
        raise ValueError("The scMixology fixture requires nonnegative integer counts")
    obs = pd.DataFrame({"cell_type": selected})
    var = pd.DataFrame({
        "chromosome": "chr" + genes.chromosome_name.astype(str),
        "start": genes.start_position,
        "end": genes.end_position,
    }).set_axis(genes.hgnc_symbol, axis=0)
    adata = ad.AnnData(sparse.csr_matrix(matrix.T.astype("int32")), obs=obs, var=var)
    adata.uns["source"] = SOURCE
    adata.uns["source_sha256"] = SOURCE_HASHES
    adata.uns["infercnv_reference_note"] = "H1975 is a cultured cancer cell line used as a relative comparator."
    output = args.output_dir / "sc_mixology_10x.h5ad"
    adata.write_h5ad(output)
    print(f"{output}: {adata.n_obs} cells x {adata.n_vars} genes; {selected.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
