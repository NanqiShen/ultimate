#!/usr/bin/env bash
# Run on a network-enabled Slurm compute node. Only filtered healthy-donor counts.
set -euo pipefail
runtime="${ULTIMATE_RUNTIME_ROOT:?}"
test -n "${SLURM_JOB_ID:-}"
out="$runtime/cache/public_data/scrna"
mkdir -p "$out"
staging=$(mktemp -d "$out/healthy_pbmc_${SLURM_JOB_ID}_XXXXXX")
base="https://zenodo.org/records/14884845/files"
pbmc3k="$base/pbmc3k_filtered_feature_bc_matrix.h5?download=1"
pbmc4k="$base/pbmc4k_filtered_feature_bc_matrix.h5?download=1"
curl -fLSs --connect-timeout 15 --max-time 150 "$pbmc3k" -o "$staging/pbmc3k.h5"
curl -fLSs --connect-timeout 15 --max-time 150 "$pbmc4k" -o "$staging/pbmc4k.h5"
"$runtime/envs/ultimate-scrna/bin/python" - "$staging" "$out" "$pbmc3k" "$pbmc4k" <<'PY'
import hashlib
import json
import os
import sys
from pathlib import Path

import anndata as ad
import scanpy as sc

stage, out = map(Path, sys.argv[1:3])
files = {"pbmc3k": stage / "pbmc3k.h5", "pbmc4k": stage / "pbmc4k.h5"}
for name, expected in {"pbmc3k": "9bf3c022611fab0f68174ae8bf1cda6b", "pbmc4k": "5287da4e170d3829d15ac36d5a13ef21"}.items():
    with files[name].open("rb") as stream:
        if hashlib.file_digest(stream, "md5").hexdigest() != expected:
            raise ValueError(f"{name} archive does not match the Zenodo record")
one = sc.read_10x_h5(files["pbmc3k"])
two = sc.read_10x_h5(files["pbmc4k"])
for frame in (one, two):
    frame.var_names_make_unique()
merged = ad.concat({"pbmc3k": one, "pbmc4k": two}, join="inner", label="batch", index_unique="-")
merged.obs["sample_id"] = merged.obs["batch"]
merged.obs["condition"] = "healthy"
path = stage / "healthy_pbmc_10x.h5ad"
merged.write_h5ad(path)
manifest = {"slurm_job_id": os.environ["SLURM_JOB_ID"], "shape": merged.shape, "sources": {}}
for (name, source), url in zip(files.items(), sys.argv[3:]):
    with source.open("rb") as stream:
        manifest["sources"][name] = {"url": url, "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}
with path.open("rb") as stream:
    manifest["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
path.replace(out / path.name)
(out / "healthy_pbmc_10x_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
print(manifest)
PY
