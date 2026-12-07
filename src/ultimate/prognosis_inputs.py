"""Local-only prognosis input contracts shared by config, runtime and exports."""

from urllib.parse import urlsplit

MODULES = {"clinical_assoc", "single_gene", "publicdb"}
MATRIX_KEYS = ("expression", "counts", "input_matrix")
CLINICAL_KEYS = ("clinical", "clinical_table")
COHORT_KEYS = (*MATRIX_KEYS, *CLINICAL_KEYS)
MAIN_KEYS = ("input_matrix", "matrix_path", "clinical_table", "gmt_path", "gmt")


def is_remote(value):
    return isinstance(value, str) and urlsplit(value.strip()).scheme.lower() in {"http", "https", "ftp", "s3", "gs"}


def cohort_specs(config):
    publicdb = (config.get("modules") or {}).get("publicdb") or {}
    return publicdb.get("cohorts") or (config.get("inputs") or {}).get("validation_cohorts") or []


def cohort_path(cohort, keys):
    return next((cohort[key] for key in keys if cohort.get(key)), None)


def iter_cohort_paths(config):
    for i, cohort in enumerate(cohort_specs(config)):
        for key in COHORT_KEYS:
            if cohort.get(key):
                yield f"cohorts.{i}.{key}", cohort[key]


def remote_prognosis_key(config, module):
    options = (config.get("modules") or {}).get(module) or {}
    raw = options.get("raw") or {}
    values = [(key, options.get(key)) for key in MAIN_KEYS]
    values += [(f"raw.{key}", raw.get(key)) for key in ("output_matrix", "clinical_table")]
    if module == "single_gene":
        values += [("resources.msigdb", (config.get("resources") or {}).get("msigdb")),
                   ("enrichment.gmt_path", (options.get("enrichment") or {}).get("gmt_path"))]
    if module == "publicdb":
        values.extend(iter_cohort_paths(config))
    return next((key for key, value in values if is_remote(value)), "")


def discovery_spec(config, options):
    cohorts = cohort_specs(config)
    if not cohorts:
        return None
    discovered = [cohort for cohort in cohorts if str(cohort.get("role", "")).lower() == "discovery"]
    if len(discovered) > 1:
        raise ValueError("publicdb requires exactly one discovery cohort")
    if discovered:
        return discovered[0]
    if any(options.get(key) for key in ("input_matrix", "matrix_path")) or (options.get("raw") or {}).get("output_matrix"):
        return None
    return cohorts[0]
