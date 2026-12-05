"""Prepare public mouse Visium and healthy-donor PBMC Multiome offline caches."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

import h5py
import numpy as np

VISIUM_DOC = "https://squidpy.scverse.org/en/latest/notebooks/tutorials/tutorial_visium_hne.html"
VISIUM_URL = "https://exampledata.scverse.org/squidpy/visium_hne_adata.h5ad"
VISIUM_SHA256 = "3571e6b84dd32c73ece8ae0bebbd4758e77c6fdd321b2bbe0d4ffa8ed56e1cbe"
PBMC_DOC = (
    "https://www.10xgenomics.com/datasets/"
    "pbmc-from-a-healthy-donor-granulocytes-removed-through-cell-sorting-3-k-1-standard-2-0-0"
)
PBMC_BASE = (
    "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/"
    "pbmc_granulocyte_sorted_3k/pbmc_granulocyte_sorted_3k_"
)
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz"


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download(url: str, output: Path) -> None:
    subprocess.run(
        ["curl", "--fail", "--location", "--silent", "--show-error", "--retry", "3",
         "--connect-timeout", "20", "--max-time", "600", "--output", str(output), url],
        check=True,
    )


def publish(stage: Path, root: Path, records: dict) -> None:
    for filename, details in records.items():
        path = stage / filename
        details.update(sha256=sha256(path), size_bytes=path.stat().st_size)
    manifest = {
        "created_at": datetime.now(timezone.utc).isoformat(),
        "slurm_job_id": os.environ["SLURM_JOB_ID"],
        "files": records,
    }
    (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    for name in (*records, "manifest.json"):
        (stage / name).replace(root / name)
    print(json.dumps(manifest), flush=True)


def cache_spatial(root: Path) -> None:
    import anndata as ad

    with TemporaryDirectory(dir=root, prefix=".prepare_") as directory:
        stage = Path(directory)
        name = "visium_hne_adata.h5ad"
        path = stage / name
        download(VISIUM_URL, path)
        data = ad.read_h5ad(path)
        spatial = data.uns.get("spatial", {})
        if sha256(path) != VISIUM_SHA256 or "spatial" not in data.obsm or not any(
            record.get("images") for record in spatial.values()
        ):
            raise ValueError("Squidpy Visium file lacks expected checksum, coordinates or images")
        publish(stage, root, {name: {
            "source": VISIUM_URL, "dataset": VISIUM_DOC, "material": "adult mouse brain coronal section",
            "spots": data.n_obs, "genes": data.n_vars,
            "annotation_columns": list(data.obs.columns),
            "libraries": {library: list(record["images"]) for library, record in spatial.items()},
        }})


def write_tss(gtf: Path, output: Path) -> int:
    count = 0
    with gzip.open(gtf, "rt") as stream, output.open("w", newline="") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "chrom", "tss", "strand", "gene_name"])
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t")
            if feature != "gene" or strand not in {"+", "-"}:
                continue
            fields = dict(re.findall(r'(\w+) "([^"]+)"', attributes))
            writer.writerow([fields["gene_id"], chrom, int(start if strand == "+" else end) - 1,
                             strand, fields.get("gene_name", "")])
            count += 1
    return count


def subset_matrix(source: Path, target: Path, n_cells: int) -> tuple[set[bytes], dict, dict]:
    with h5py.File(source) as original, h5py.File(target, "w") as result:
        matrix = original["matrix"]
        kinds, counts = np.unique(matrix["features/feature_type"][:].astype(str), return_counts=True)
        features = dict(zip(kinds.tolist(), counts.tolist()))
        barcodes = matrix["barcodes"][:]
        keep = np.sort(np.random.default_rng(23).choice(len(barcodes), min(n_cells, len(barcodes)), replace=False))
        selected = barcodes[keep]
        pointers = matrix["indptr"][:].astype(np.int64)
        starts, ends = pointers[keep], pointers[keep + 1]
        offsets = np.r_[0, np.cumsum(ends - starts)]
        result.attrs.update(original.attrs)
        new = result.create_group("matrix")
        new.attrs.update(matrix.attrs)
        matrix.copy("features", new)
        new["barcodes"] = selected
        new["shape"] = [matrix["shape"][0], len(selected)]
        new["indptr"] = offsets
        for key in ("indices", "data"):
            values = matrix[key][:]
            subset = new.create_dataset(key, shape=(int(offsets[-1]),), dtype=values.dtype, compression="gzip")
            buffer = np.empty(offsets[-1], dtype=values.dtype)
            for start, end, lo, hi in zip(starts, ends, offsets[:-1], offsets[1:]):
                buffer[lo:hi] = values[start:end]
            subset[:] = buffer
    return set(selected), {"barcodes": len(barcodes), "features": features}, {"barcodes": len(selected), "features": features}


def cache_multiome(root: Path, subset_cells: int) -> None:
    with TemporaryDirectory(dir=root, prefix=".prepare_") as directory:
        stage = Path(directory)
        matrix = "filtered_feature_bc_matrix.h5"
        fragments = "atac_fragments.tsv.gz"
        tss = "tss_hg38.tsv"
        gtf = "gencode.v32.annotation.gtf.gz"
        for name in (matrix, fragments):
            download(PBMC_BASE + name, stage / name)
        download(GTF_URL, stage / gtf)
        tss_rows = write_tss(stage / gtf, stage / tss)
        matrix_subset = "validation_feature_bc_matrix.h5"
        fragments_subset = "validation_fragments.tsv.gz"
        barcodes, input_shape, subset_shape = subset_matrix(stage / matrix, stage / matrix_subset, subset_cells)
        scanned = retained = 0
        with gzip.open(stage / fragments, "rb") as source, gzip.open(stage / fragments_subset, "wb", compresslevel=3) as target:
            for line in source:
                if line.startswith(b"#"):
                    target.write(line)
                    continue
                scanned += 1
                if line.rsplit(b"\t", 2)[1] in barcodes:
                    target.write(line)
                    retained += 1
        if not retained or not tss_rows or not {"Gene Expression", "Peaks"}.issubset(input_shape["features"]):
            raise ValueError("Public Multiome cache failed pairing or coordinate validation")
        publish(stage, root, {
            matrix: {"source": PBMC_BASE + matrix, "dataset": PBMC_DOC, "material": "healthy donor PBMC", **input_shape},
            fragments: {"source": PBMC_BASE + fragments, "dataset": PBMC_DOC, "fragment_records": scanned},
            tss: {"source": GTF_URL, "source_sha256": sha256(stage / gtf), "rows": tss_rows,
                  "genome": "GRCh38", "coordinate_system": "0-based gene boundary, strand-aware"},
            matrix_subset: {"derived_from": matrix, "barcode_selection": "uniform, seed 23", **subset_shape},
            fragments_subset: {"derived_from": fragments, "barcodes_from": matrix_subset, "fragment_records": retained},
        })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_root", type=Path)
    parser.add_argument("--dataset", choices=("spatial", "multiome"), required=True)
    parser.add_argument("--subset-cells", type=int, default=1200)
    args = parser.parse_args()
    if os.environ.get("SLURMD_NODENAME") != "node70" or not os.environ.get("SLURM_JOB_ID"):
        parser.error("Submit this explicit download job via Slurm on node70.")
    if args.subset_cells < 1:
        parser.error("--subset-cells must be positive.")
    root = args.public_root / args.dataset
    root.mkdir(parents=True, exist_ok=True)
    if args.dataset == "spatial":
        cache_spatial(root)
    else:
        cache_multiome(root, args.subset_cells)


if __name__ == "__main__":
    main()
