"""Path contracts for offline non-transcriptomic bulk workflows."""

from ultimate.prognosis_inputs import is_remote

MODULES = {"proteomics", "methylation", "wgcna"}
PATH_KEYS = ("input_matrix", "matrix_path", "samplesheet", "clinical_table", "probe_annotation", "gmt", "gmt_path")


def remote_nonrna_key(config, module):
    if module not in MODULES:
        return ""
    options = (config.get("modules") or {}).get(module) or {}
    raw = options.get("raw") or {}
    samples = config.get("samples")
    global_sheet = samples.get("samplesheet") if isinstance(samples, dict) else None
    values = list(options.items())
    values.extend((f"raw.{key}", value) for key, value in raw.items())
    sample_rows = samples.get("items") if isinstance(samples, dict) else samples
    for index, row in enumerate(sample_rows or []):
        if isinstance(row, dict):
            values.extend((f"samples.items.{index}.{key}", value) for key, value in row.items())
    values.extend([
        ("samples.samplesheet", global_sheet),
        ("resources.msigdb", (config.get("resources") or {}).get("msigdb")),
        ("enrichment.gmt_path", (config.get("enrichment") or {}).get("gmt_path")),
        ("module.enrichment.gmt_path", (options.get("enrichment") or {}).get("gmt_path")),
    ])
    return next((key for key, value in values if is_remote(value)), "")
