"""Local scRNA priors shared by configuration, analysis, and reproducibility."""
import hashlib
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd

from ultimate.paths import cache_root


PRIOR_NAMES = ("progeny", "collectri")


def is_remote_prior(value) -> bool:
    return str(value).strip().partition(":")[0].lower() in {"http", "https", "ftp", "s3"}


def prior_location(config: dict, name: str) -> tuple[str, str]:
    module = (config.get("modules") or {}).get("scrna") or {}
    resources = config.get("resources") or {}
    if value := module.get(f"{name}_resource"):
        return str(value), "module_local"
    if value := resources.get(name):
        return str(value), "resource_local"
    organism = (config.get("project") or {}).get("organism", "human")
    suffix = "_top500" if name == "progeny" else ""
    return str(cache_root() / "public_data" / "priors" / f"{name}_{organism}{suffix}.tsv"), "runtime_cache"


def load_local_prior(location: str) -> pd.DataFrame:
    if is_remote_prior(location):
        raise ValueError("remote_url_not_allowed")
    path = Path(location)
    payload = path.read_bytes()
    frame = pd.read_csv(BytesIO(payload), sep="," if path.suffix.lower() == ".csv" else "\t",
                        dtype={"source": str, "target": str})
    required = ["source", "target", "weight"]
    if not set(required).issubset(frame.columns):
        raise ValueError("prior_columns_required:source,target,weight")
    frame = frame[required].copy()
    for column in ("source", "target"):
        frame[column] = frame[column].str.strip()
        if frame[column].isna().any() or frame[column].eq("").any():
            raise ValueError("prior_contains_empty_source_or_target")
    frame["weight"] = pd.to_numeric(frame["weight"], errors="raise")
    if frame.empty or not np.isfinite(frame.weight).all() or frame.duplicated(["source", "target"]).any():
        raise ValueError("prior_empty_nonfinite_or_duplicate_edges")
    frame.attrs["sha256"] = hashlib.sha256(payload).hexdigest()
    return frame
