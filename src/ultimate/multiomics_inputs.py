"""Local input resolution for spatial and chromatin modules."""

import re
from pathlib import Path

import pandas as pd

from ultimate.paths import cache_root

INPUTS_BY_MODULE = {
    "spatial": (
        "input_h5ad", "input_path", "spaceranger_output", "visium_dir", "coordinates",
        "coordinate_table", "expression_matrix", "count_matrix", "matrix_path", "public_data_dir",
    ),
    "scatac": (
        "input_h5", "input_h5ad", "input_path", "peak_matrix", "count_matrix", "matrix_path",
        "fragments", "fragments_tbi", "atac_fragments", "tss_reference", "cellranger_atac_output",
        "motif_peak_table", "motif_database", "motif_mapping", "gene_peak_table", "gene_activity_mapping",
        "annotation_table", "cell_metadata", "metadata", "cell_metadata_table",
    ),
    "multiome": (
        "input_h5", "input_h5mu", "input_path", "feature_matrix", "matrix_path", "rna_matrix",
        "atac_matrix", "peak_matrix", "count_matrix", "tss_reference", "gene_coordinates",
    ),
}


def is_remote_input(value) -> bool:
    return str(value).strip().partition(":")[0].lower() in {"http", "https", "ftp", "s3"}


def remote_input_key(config: dict, module: str) -> str:
    settings = (config.get("modules") or {}).get(module) or {}
    raw = settings.get("raw") or {}
    resources = config.get("resources") or {}
    for scope, inputs in ((module, settings), (f"{module}.raw", raw)):
        for key in INPUTS_BY_MODULE[module]:
            if isinstance(inputs, dict) and inputs.get(key) and is_remote_input(inputs[key]):
                return f"{scope}.{key}"
    if module in {"scatac", "multiome"} and resources.get("tss_reference") and is_remote_input(resources["tss_reference"]):
        return "resources.tss_reference"
    return ""


def local_input(base: Path, value) -> Path:
    if is_remote_input(value):
        raise ValueError("remote_url_not_allowed")
    path = Path(str(value)).expanduser()
    return path if path.is_absolute() else (base / path).resolve()


def public_visium_path(config: dict) -> Path:
    module = (config.get("modules") or {}).get("spatial") or {}
    base = Path(str(config.get("_config_path") or ".")).resolve().parent
    directory = module.get("public_data_dir")
    folder = local_input(base, directory) if directory else cache_root() / "public_data" / "spatial"
    direct = folder / "visium_hne_adata.h5ad"
    legacy = folder / "cache" / "anndata" / direct.name
    return legacy if not direct.is_file() and legacy.is_file() else direct


def tss_reference_path(config: dict, module: str) -> Path:
    settings = (config.get("modules") or {}).get(module) or {}
    raw = settings.get("raw") or {}
    raw = raw if isinstance(raw, dict) else {}
    name = (
        settings.get("tss_reference") or settings.get("gene_coordinates") or raw.get("tss_reference")
        or raw.get("gene_coordinates") or (config.get("resources") or {}).get("tss_reference")
    )
    if name:
        return local_input(Path(str(config.get("_config_path") or ".")).resolve().parent, name)
    organism = (config.get("project") or {}).get("organism", "human")
    genome = str(settings.get("genome") or ("mm10" if organism == "mouse" else "hg38")).lower()
    genome = {"grch38": "hg38", "grch37": "hg19", "grcm38": "mm10", "grcm39": "mm39"}.get(genome, genome)
    if genome not in {"hg38", "mm10", "mm39", "hg19"}:
        raise ValueError("Unsupported TSS reference genome")
    return cache_root() / "public_data" / "multiome" / f"tss_{genome}.tsv"


_INTERVAL = re.compile(r"^(.+?)[:_-](\d+)[-:](\d+)$")


def parse_interval(value: str) -> tuple[str, int, int] | None:
    match = _INTERVAL.fullmatch(str(value).strip())
    if match:
        chrom, start, end = match.groups()
        if int(start) < int(end):
            return chrom, int(start), int(end)
    return None


def read_tss_reference(path: Path) -> pd.DataFrame:
    """Read strand-aware 0-based TSS coordinates from a local TSV."""
    reference = pd.read_csv(path, sep="\t", dtype={"gene": str, "chrom": str})
    columns = {"gene", "chrom", "tss", "strand"}
    if not columns.issubset(reference.columns):
        raise ValueError("tss_reference_requires_gene_chrom_tss_strand")
    tss = pd.to_numeric(reference["tss"], errors="coerce")
    valid = tss.notna() & (tss >= 0) & (tss % 1 == 0) & reference["strand"].isin(["+", "-"])
    valid &= reference["gene"].notna() & reference["chrom"].notna()
    reference = reference.loc[valid].copy()
    if reference.empty:
        raise ValueError("tss_reference_has_no_valid_coordinates")
    reference["tss"] = tss[valid].astype("int64")
    return reference
