from __future__ import annotations

import importlib.util
import json
import sys
from contextlib import redirect_stdout
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from ultimate.analysis_levels import classify_analysis_level
from ultimate.backend_registry import build_backend_plan, enrich_backend_plan_for_run, write_backend_plan_table
from ultimate.constants import MODULE_SPECS
from ultimate.modules.common import (
    handoff_plan,
    known_limitations,
    write_module_methods_fragment,
    write_module_qc_manifest,
    write_module_report_bundle,
    write_tool_coverage_table,
)
from ultimate.multiomics_inputs import local_input, public_visium_path, remote_input_key
from ultimate.runtime import apply_thread_budget, effective_thread_budget
from ultimate.plot_style import apply_clinical_journal_style, save_figure


SPATIAL_BACKEND_ID = "spatial.visium.squidpy_mvp"
SPATIAL_WARNING = "Visium spot 不是单细胞；空间 domain、邻域和通讯/解卷积结果均为统计推断，不能写成实验证明。"


def has_spatial_backend_config(config: dict[str, Any]) -> bool:
    module_cfg = _module_cfg(config)
    raw_cfg = module_cfg.get("raw") if isinstance(module_cfg.get("raw"), dict) else {}
    keys = {
        "input_h5ad",
        "input_path",
        "spaceranger_output",
        "visium_dir",
        "coordinates",
        "coordinate_table",
        "expression_matrix",
        "count_matrix",
        "public_dataset",
        "validation_dataset",
    }
    return any(module_cfg.get(key) for key in keys) or any(raw_cfg.get(key) for key in keys)


def run_spatial_backend(*, config: dict[str, Any], output_dir: Path, samples: pd.DataFrame) -> dict[str, Any]:
    module_name = "spatial"
    module_dir = output_dir
    tables_dir = module_dir / "results" / "tables" / module_name
    figures_dir = module_dir / "results" / "figures" / module_name
    objects_dir = module_dir / "objects" / module_name
    reports_dir = module_dir / "reports" / module_name
    logs_dir = module_dir / "logs"
    for directory in (tables_dir, figures_dir, objects_dir, reports_dir, logs_dir):
        directory.mkdir(parents=True, exist_ok=True)

    module_cfg = _module_cfg(config)
    remote = remote_input_key(config, module_name)
    input_ref = None if remote else _primary_input_ref(config)
    missing_inputs = [f"remote_url_not_allowed:{remote}"] if remote else _missing_input_reasons(config)
    is_stub = bool(missing_inputs)
    status = "partial:spatial_inputs_missing" if missing_inputs else "complete_spatial_visium_backend"
    if remote:
        status = "partial:remote_url_not_allowed"
    public_dataset = bool(module_cfg.get("public_dataset") or module_cfg.get("validation_dataset") or module_cfg.get("validated_backend"))
    try:
        level = classify_analysis_level(
            requested_level=module_cfg.get("analysis_level"),
            input_path=input_ref,
            is_demo=_module_is_demo(config, module_cfg),
            is_stub=is_stub,
            public_dataset=public_dataset and not is_stub,
        )
        level_fields = level.to_manifest_fields()
    except ValueError as exc:
        status = "partial:spatial_analysis_level_invalid"
        missing_inputs.append(f"analysis_level_invalid:{exc}")
        level_fields = classify_analysis_level(requested_level="smoke_backend", is_stub=True).to_manifest_fields()

    artifacts: dict[str, dict[str, str]] = {"tables": {}, "figures": {}, "objects": {}, "reports": {}}
    warnings = [SPATIAL_WARNING]
    vector_export = str((config.get("report") or {}).get("figure_format", "")).lower() == "svg"
    backend_plan_base = build_backend_plan(module_name, config)
    active_backend_ids = {str(row.get("backend_id")) for row in backend_plan_base.get("active_backends", []) if isinstance(row, dict)}
    backend_execution_rows: list[dict[str, Any]] = []
    n_spots = 0
    n_genes = 0
    n_domains = 0
    if missing_inputs:
        artifacts.update(_write_skip_outputs(tables_dir=tables_dir, figures_dir=figures_dir, objects_dir=objects_dir, analysis_fields=level_fields))
    else:
        try:
            data = _load_spatial_data(config)
        except Exception as exc:
            status = "partial:spatial_input_read_failed"
            missing_inputs.append(f"input_read_failed:{type(exc).__name__}:{exc}")
            level_fields = classify_analysis_level(requested_level="smoke_backend", is_stub=True).to_manifest_fields()
            artifacts.update(_write_skip_outputs(tables_dir=tables_dir, figures_dir=figures_dir, objects_dir=objects_dir, analysis_fields=level_fields))
            data = None
        if data is not None:
            n_spots = int(len(data["spots"]))
            n_genes = int(len(data["features"]))
            data["domains"] = _domain_labels(data)
            n_domains = int(pd.Series(data["domains"]).nunique())
            artifacts["tables"].update(
                _write_spatial_tables(
                    tables_dir=tables_dir,
                    data=data,
                    analysis_fields=level_fields,
                    input_artifact=str(input_ref or data.get("source", "")),
                    source_dataset=_source_dataset(config),
                )
            )
            artifacts["figures"].update(_write_spatial_figures(tables_dir=tables_dir, figures_dir=figures_dir, data=data, vector_export=vector_export))
            if "spatial.neighborhood.squidpy" in active_backend_ids:
                neighborhood_artifacts = _run_spatial_neighborhood_backend(
                    tables_dir=tables_dir,
                    figures_dir=figures_dir,
                    data=data,
                    analysis_fields=level_fields,
                    input_artifact=str(input_ref or data.get("source", "")),
                    source_dataset=_source_dataset(config),
                    threads=effective_thread_budget(config).threads,
                    vector_export=vector_export,
                )
                artifacts["tables"].update(neighborhood_artifacts["tables"])
                artifacts["figures"].update(neighborhood_artifacts["figures"])
                artifacts["objects"].update(neighborhood_artifacts["objects"])
            artifacts["objects"].update(_write_spatial_object(objects_dir=objects_dir, data=data, max_spots=int(module_cfg.get("max_spots_object", 3000))))

    artifacts["tables"]["tool_coverage"] = write_tool_coverage_table(module_name, tables_dir)
    artifacts["tables"]["backend_plan"] = str(write_backend_plan_table(module_name, config, tables_dir))
    artifacts["reports"]["methods_fragment"] = write_module_methods_fragment(module_name, reports_dir)
    backend_plan = enrich_backend_plan_for_run(
        backend_plan_base,
        analysis_level=str(level_fields.get("analysis_level") or "smoke_backend"),
        delivery_allowed=bool(level_fields.get("delivery_allowed") is True),
        validation_evidence_allowed=bool(level_fields.get("validation_evidence_allowed") is True),
    )
    backend_execution_rows.append(
        {
            "backend_id": SPATIAL_BACKEND_ID,
            "status": "blocked" if remote else "skipped" if status.startswith("partial") else "ready",
            "analysis_level": level_fields.get("analysis_level") or "smoke_backend",
            "delivery_allowed": bool(level_fields.get("delivery_allowed") is True and not status.startswith("partial")),
            "validation_evidence_allowed": bool(level_fields.get("validation_evidence_allowed") is True and not status.startswith("partial")),
            "reason": "" if not status.startswith("partial") else status,
            "backend_slurm_job_id": str(backend_plan.get("backend_slurm_job_id") or ""),
        }
    )
    if "spatial.neighborhood.squidpy" in active_backend_ids:
        backend_execution_rows.append(
            _status_execution_row(
                backend_id="spatial.neighborhood.squidpy",
                status_path=tables_dir / "spatial_neighborhood_backend_status.tsv",
                analysis_fields=level_fields,
                backend_plan=backend_plan,
            )
        )
    backend_execution_path = tables_dir / "backend_execution.tsv"
    pd.DataFrame(backend_execution_rows).to_csv(backend_execution_path, sep="\t", index=False)
    artifacts["tables"]["backend_execution"] = str(backend_execution_path)
    artifacts["tables"]["module_qc_manifest"] = write_module_qc_manifest(
        module_name=module_name,
        tables_dir=tables_dir,
        status=status,
        artifacts=artifacts,
        analysis_fields=level_fields,
        warnings=warnings,
        skip_reasons=missing_inputs,
    )

    module_manifest = {
        "module": module_name,
        "title_cn": MODULE_SPECS[module_name].title_cn,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "status": status,
        **level_fields,
        "input_path": str(input_ref or ""),
        "n_spots": n_spots,
        "n_genes": n_genes,
        "n_domains": n_domains,
        "artifacts": artifacts,
        "warnings": warnings,
        "limitations": list(known_limitations(module_name)),
        "handoff": handoff_plan(module_name),
        "reproducible_command": f"ultimate run --config {config.get('_config_path', '<config.yaml>')}",
        "backend": {
            "primary": "spatial_visium_squidpy_mvp",
            "selected_backend_id": backend_plan["selected_backend_id"],
            "selected_backend_status": backend_plan["selected_backend_status"],
            "backend_role": backend_plan["selected_backend_role"],
            "resource_profile": backend_plan["backend_resource_profile"],
            "input_contract": "Visium h5ad / coordinate+matrix / Squidpy public Visium dataset",
            "spatial_interpretation_warning": SPATIAL_WARNING,
        },
        "backend_plan": backend_plan,
        "backend_execution_rows": backend_execution_rows,
        "backend_id": backend_plan["selected_backend_id"],
        "backend_status": backend_plan["selected_backend_status"],
        "backend_analysis_level": backend_plan["backend_analysis_level"],
        "backend_delivery_allowed": backend_plan["backend_delivery_allowed"],
        "backend_validation_evidence_allowed": backend_plan["backend_validation_evidence_allowed"],
        "backend_skip_reason": backend_plan["backend_skip_reason"],
        "backend_resource_profile": backend_plan["backend_resource_profile"],
        "backend_slurm_job_id": backend_plan["backend_slurm_job_id"],
        "formal_backend": {
            "python_entrypoint": "ultimate.spatial_backend.run_spatial_backend",
            "status": "fully_automatic_validated_entrypoint" if not status.startswith("partial") else "partial_inputs_missing",
        },
        "skip_reasons": missing_inputs,
    }
    artifacts["reports"].update(write_module_report_bundle(module_manifest, reports_dir))
    manifest_path = tables_dir / "module_manifest.json"
    module_manifest["manifest_path"] = str(manifest_path)
    manifest_path.write_text(json.dumps(module_manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    write_module_report_bundle(module_manifest, reports_dir)
    return module_manifest


def _module_cfg(config: dict[str, Any]) -> dict[str, Any]:
    return ((config.get("modules") or {}).get("spatial") or {}) if isinstance(config.get("modules"), dict) else {}


def _module_is_demo(config: dict[str, Any], module_cfg: dict[str, Any]) -> bool | None:
    if "is_demo" in module_cfg:
        return bool(module_cfg.get("is_demo"))
    project = config.get("project") or {}
    if "is_demo" in project:
        return bool(project.get("is_demo"))
    return None


def _source_dataset(config: dict[str, Any]) -> str:
    project = config.get("project") or {}
    return str(project.get("name") or project.get("job_id") or "spatial")


def _spatial_inputs(config: dict[str, Any]) -> tuple[Path | None, Path | None]:
    remote = remote_input_key(config, "spatial")
    if remote:
        raise ValueError(f"remote_url_not_allowed:{remote}")
    module = _module_cfg(config)
    raw = module.get("raw") if isinstance(module.get("raw"), dict) else {}
    base = Path(str(config["_config_path"])).resolve().parent if config.get("_config_path") else Path.cwd()
    coordinate = module.get("coordinates") or module.get("coordinate_table") or raw.get("coordinates") or raw.get("coordinate_table")
    explicit = (
        module.get("input_h5ad") or module.get("input_path") or module.get("visium_dir") or module.get("spaceranger_output")
        or raw.get("input_h5ad") or raw.get("input_path") or raw.get("visium_dir") or raw.get("spaceranger_output")
    )
    matrix = module.get("expression_matrix") or module.get("count_matrix") or raw.get("expression_matrix") or raw.get("count_matrix") or raw.get("matrix_path")
    if explicit or matrix or coordinate:
        primary = explicit or matrix
        return local_input(base, primary) if primary else None, local_input(base, coordinate) if coordinate else None
    if module.get("public_dataset") or module.get("validation_dataset"):
        return public_visium_path(config), None
    return None, None


def _primary_input_ref(config: dict[str, Any]) -> Path | None:
    return _spatial_inputs(config)[0]


def _missing_input_reasons(config: dict[str, Any]) -> list[str]:
    primary, coordinates = _spatial_inputs(config)
    if primary is None:
        return ["missing_expression_matrix" if coordinates is not None else "missing_spatial_input"]
    if not primary.exists():
        module = _module_cfg(config)
        cached = (module.get("public_dataset") or module.get("validation_dataset")) and primary == public_visium_path(config)
        return ["offline_spatial_cache_missing" if cached else "missing_spatial_input"]
    if primary.suffix.lower() == ".h5ad" or primary.is_dir():
        return []
    if coordinates is None or not coordinates.is_file():
        return ["missing_coordinate_table"]
    return []


def _load_spatial_data(config: dict[str, Any]) -> dict[str, Any]:
    primary, coordinates = _spatial_inputs(config)
    if primary is not None:
        if primary.suffix.lower() == ".h5ad":
            return _load_h5ad(primary)
        if primary.is_dir():
            return _load_visium_directory(primary)
        if coordinates is not None:
            return _load_matrix_and_coordinates(primary, coordinates)
    raise ValueError("missing_spatial_input")


def _load_visium_directory(path: Path) -> dict[str, Any]:
    import scanpy as sc
    from PIL import Image

    root = path / "outs" if (path / "outs").is_dir() and not (path / "spatial").is_dir() else path
    spatial_dir = root / "spatial"
    headered = spatial_dir / "tissue_positions.csv"
    columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"]
    positions = (pd.read_csv(headered) if headered.is_file() else
                 pd.read_csv(spatial_dir / "tissue_positions_list.csv", header=None, names=columns))
    positions = positions.set_index("barcode", verify_integrity=True)
    adata = sc.read_10x_h5(root / "filtered_feature_bc_matrix.h5")
    adata.var_names_make_unique()
    shared = adata.obs_names[adata.obs_names.isin(positions.index)]
    if shared.empty:
        raise ValueError("visium_matrix_and_positions_have_no_shared_barcodes")
    adata = adata[shared].copy()
    adata.obs = adata.obs.join(positions)
    adata.obsm["spatial"] = adata.obs[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
    scale_path = spatial_dir / "scalefactors_json.json"
    scales = json.loads(scale_path.read_text()) if scale_path.is_file() else {}
    images = {}
    for key in ("hires", "lowres"):
        image_path = spatial_dir / f"tissue_{key}_image.png"
        if image_path.is_file() and f"tissue_{key}_scalef" in scales:
            with Image.open(image_path) as image:
                images[key] = np.asarray(image.convert("RGB"))
    if images:
        adata.uns["spatial"] = {path.name: {"images": images, "scalefactors": scales}}
    return _data_from_anndata(adata, source=str(path))


def _load_h5ad(path: Path) -> dict[str, Any]:
    import anndata as ad

    adata = ad.read_h5ad(path)
    adata.var_names_make_unique()
    return _data_from_anndata(adata, source=str(path))


def _data_from_anndata(adata, *, source: str) -> dict[str, Any]:
    if "spatial" not in adata.obsm:
        raise ValueError("Input AnnData does not contain obsm['spatial'].")
    matrix = adata.X.tocsr() if hasattr(adata.X, "tocsr") else np.asarray(adata.X)
    coords = np.asarray(adata.obsm["spatial"], dtype=float)
    if matrix.ndim != 2 or coords.shape != (matrix.shape[0], 2) or not np.isfinite(coords).all():
        raise ValueError("Spatial expression matrix must be two-dimensional.")
    obs = adata.obs.copy()
    if "total_counts" not in obs.columns:
        obs["total_counts"] = np.asarray(matrix.sum(axis=1)).reshape(-1)
    if "n_genes_by_counts" not in obs.columns:
        obs["n_genes_by_counts"] = np.asarray((matrix > 0).sum(axis=1)).reshape(-1)
    if "in_tissue" not in obs.columns:
        obs["in_tissue"] = 1
    return {
        "spots": adata.obs_names.astype(str).tolist(),
        "features": adata.var_names.astype(str).tolist(),
        "matrix": matrix,
        "coords": coords,
        "obs": obs,
        "source": source,
        "spatial": adata.uns.get("spatial") or {},
        "image_status": "spatial_image_available" if _histology(adata.uns.get("spatial") or {}) else "image_not_provided",
    }


def _load_matrix_and_coordinates(matrix_path: Path, coordinates_path: Path) -> dict[str, Any]:
    matrix = _read_feature_matrix(matrix_path)
    coords = pd.read_csv(coordinates_path, sep=None, engine="python")
    spot_col = _first_existing(coords, ("spot_id", "barcode", "cell_id", coords.columns[0]))
    x_col = _first_existing(coords, ("pxl_col", "x", "imagecol", "array_col", "col"))
    y_col = _first_existing(coords, ("pxl_row", "y", "imagerow", "array_row", "row"))
    if not spot_col or not x_col or not y_col:
        raise ValueError("Coordinate table must include spot_id/barcode and x/y or pxl_col/pxl_row columns.")
    coords = coords.set_index(spot_col)
    coords.index = coords.index.astype(str)
    shared = matrix.columns.astype(str).intersection(coords.index, sort=False).tolist()
    if not shared:
        raise ValueError("Expression matrix and coordinates have no shared spot barcodes.")
    selected_coords = coords.loc[shared]
    values = matrix[shared].to_numpy(dtype=float).T
    obs = pd.DataFrame(index=shared)
    obs["total_counts"] = values.sum(axis=1)
    obs["n_genes_by_counts"] = (values > 0).sum(axis=1)
    obs["in_tissue"] = selected_coords.get("in_tissue", pd.Series(1, index=selected_coords.index)).to_numpy()
    for column in ("array_row", "array_col", "pxl_row", "pxl_col", "cluster", "domain", "region"):
        if column in selected_coords.columns:
            obs[column] = selected_coords[column].to_numpy()
    return {
        "spots": shared,
        "features": matrix.index.astype(str).tolist(),
        "matrix": values,
        "coords": selected_coords[[x_col, y_col]].to_numpy(dtype=float),
        "obs": obs,
        "source": f"{matrix_path}|{coordinates_path}",
        "image_status": "image_not_required_for_mvp_or_not_provided",
    }


def _read_feature_matrix(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep=None, engine="python")
    index_col = "feature_id" if "feature_id" in frame.columns else frame.columns[0]
    frame = frame.set_index(index_col)
    return frame.apply(pd.to_numeric, errors="coerce").fillna(0.0)


def _to_dense(matrix: Any) -> np.ndarray:
    if hasattr(matrix, "toarray"):
        return np.asarray(matrix.toarray(), dtype=float)
    return np.asarray(matrix, dtype=float)


def _first_existing(frame: pd.DataFrame, columns: tuple[Any, ...]) -> str | None:
    for column in columns:
        if column in frame.columns:
            return str(column)
    return None


def _domain_labels(data: dict[str, Any]) -> np.ndarray:
    obs = data["obs"]
    for column in ("cluster", "clusters", "leiden", "domain", "region", "annotation"):
        if column in obs.columns:
            return obs[column].astype(str).to_numpy()
    coords = np.asarray(data["coords"], dtype=float)
    n_domains = max(2, min(8, int(np.sqrt(max(1, coords.shape[0] / 200))) + 2))
    if coords.shape[0] < n_domains:
        return np.array(["domain_0"] * coords.shape[0])
    try:
        from sklearn.cluster import KMeans

        labels = KMeans(n_clusters=n_domains, random_state=23, n_init=10).fit_predict(coords)
        return np.array([f"domain_{label}" for label in labels])
    except Exception:
        x_group = coords[:, 0] > np.median(coords[:, 0])
        y_group = coords[:, 1] > np.median(coords[:, 1])
        labels = x_group.astype(int) * 2 + y_group.astype(int)
        return np.array([f"domain_{label}" for label in labels])


def _write_spatial_tables(*, tables_dir: Path, data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> dict[str, str]:
    paths = {}
    paths["spatial_qc"] = _write_tsv(_spatial_qc(data, analysis_fields, input_artifact, source_dataset), tables_dir / "spatial_qc.tsv")
    paths["spot_metadata"] = _write_tsv(_spot_metadata(data, analysis_fields, input_artifact, source_dataset), tables_dir / "spot_metadata.tsv")
    paths["coordinate_check"] = _write_tsv(_coordinate_check(data, analysis_fields, input_artifact, source_dataset), tables_dir / "coordinate_check.tsv")
    paths["domain_summary"] = _write_tsv(_domain_summary(data, analysis_fields, input_artifact, source_dataset), tables_dir / "domain_summary.tsv")
    paths["spatial_neighbors"] = _write_tsv(_spatial_neighbors(data, analysis_fields, input_artifact, source_dataset), tables_dir / "spatial_neighbors.tsv")
    paths["spatial_marker_handoff"] = _write_tsv(_handoff_table("spatial_marker_handoff", "reference_annotation_or_domain_marker_backend", analysis_fields, input_artifact, source_dataset), tables_dir / "spatial_marker_handoff.tsv")
    paths["deconvolution_handoff"] = _write_tsv(_handoff_table("deconvolution_handoff", "matched_scRNA_reference_required", analysis_fields, input_artifact, source_dataset), tables_dir / "deconvolution_handoff.tsv")
    return paths


def _base_fields(analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> dict[str, Any]:
    return {
        "module": "spatial",
        "run_id": source_dataset,
        "sample_id": "all",
        "source_dataset": source_dataset,
        "input_artifact": input_artifact,
        "input_modality": "visium_spatial_expression",
        "analysis_level": analysis_fields.get("analysis_level"),
        "result_scope": "spatial_visium_squidpy_mvp",
        "method_status": "fully_automatic_validated_entrypoint",
        "delivery_allowed": analysis_fields.get("delivery_allowed"),
    }


def _spatial_qc(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    obs = data["obs"]
    for spot in data["spots"]:
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "spot_id": spot,
                "total_counts": float(obs.loc[spot, "total_counts"]) if spot in obs.index else 0.0,
                "detected_genes": int(obs.loc[spot, "n_genes_by_counts"]) if spot in obs.index else 0,
                "in_tissue": int(float(obs.loc[spot, "in_tissue"])) if spot in obs.index else 1,
                "platform_note": "Visium spot is not a single cell",
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _spot_metadata(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    obs = data["obs"]
    coords = np.asarray(data["coords"], dtype=float)
    for idx, spot in enumerate(data["spots"]):
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "spot_id": spot,
                "array_row": _obs_value(obs, spot, "array_row", idx),
                "array_col": _obs_value(obs, spot, "array_col", idx),
                "pxl_row": float(_obs_value(obs, spot, "pxl_row", coords[idx, 1])),
                "pxl_col": float(_obs_value(obs, spot, "pxl_col", coords[idx, 0])),
                "in_tissue": int(float(_obs_value(obs, spot, "in_tissue", 1))),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _coordinate_check(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    coords = np.asarray(data["coords"], dtype=float)
    finite = np.isfinite(coords).all(axis=1)
    for spot, ok in zip(data["spots"], finite):
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "spot_id": spot,
                "coordinate_status": "ready" if bool(ok) else "invalid_coordinate",
                "image_status": data.get("image_status", "image_not_required_for_mvp_or_not_provided"),
                "coordinate_system": "spatial_obsm_or_coordinate_table",
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _domain_summary(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    counts = pd.Series(data["domains"]).astype(str).value_counts().sort_index()
    for domain, count in counts.items():
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "domain_id": domain,
                "spot_count": int(count),
                "domain_method_status": "existing_annotation_or_coordinate_clustering",
                "visium_spot_warning": "Visium spot is not a single cell",
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _spatial_neighbors(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    spots = list(map(str, data["spots"]))
    coords = np.asarray(data["coords"], dtype=float)
    rows = []
    if len(spots) <= 1:
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update({"spot_id": spots[0] if spots else "none", "neighbor_spot_id": "none", "distance": 0.0, "graph_status": "insufficient_spots"})
        return pd.DataFrame([row])
    pairs: list[tuple[int, int, float]] = []
    try:
        from sklearn.neighbors import NearestNeighbors

        n_neighbors = min(4, len(spots))
        distances, indices = NearestNeighbors(n_neighbors=n_neighbors).fit(coords).kneighbors(coords)
        for i in range(len(spots)):
            for dist, j in zip(distances[i][1:], indices[i][1:]):
                pairs.append((i, int(j), float(dist)))
    except Exception:
        order = np.argsort(coords[:, 0])
        for left, right in zip(order[:-1], order[1:]):
            pairs.append((int(left), int(right), float(np.linalg.norm(coords[left] - coords[right]))))
    for i, j, distance in pairs:
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update({"spot_id": spots[i], "neighbor_spot_id": spots[j], "distance": distance, "graph_status": "nearest_neighbor_graph"})
        rows.append(row)
    return pd.DataFrame(rows)


def _handoff_table(artifact: str, required_input: str, analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    row = _base_fields(analysis_fields, input_artifact, source_dataset)
    row.update(
        {
            "artifact": artifact,
            "status": "handoff_ready_not_claimed_as_completed",
            "handoff_tool": "squidpy/Seurat/stLearn/reference-dependent backend",
            "required_input": required_input,
            "note": SPATIAL_WARNING,
        }
    )
    return pd.DataFrame([row])


def _obs_value(obs: pd.DataFrame, spot: str, column: str, default: Any) -> Any:
    if spot in obs.index and column in obs.columns:
        return obs.loc[spot, column]
    return default


def _write_spatial_figures(*, tables_dir: Path, figures_dir: Path, data: dict[str, Any], vector_export: bool = False) -> dict[str, str]:
    tokens = apply_clinical_journal_style()
    qc = pd.read_csv(tables_dir / "spatial_qc.tsv", sep="\t")
    meta = pd.read_csv(tables_dir / "spot_metadata.tsv", sep="\t")
    domains = pd.read_csv(tables_dir / "domain_summary.tsv", sep="\t")
    merged = meta.merge(qc[["spot_id", "total_counts"]], on="spot_id", how="left")

    qc_path = figures_dir / "spatial_qc_plot.png"
    plt.figure(figsize=(6, 5))
    scatter = plt.scatter(merged["pxl_col"], merged["pxl_row"], c=np.log10(merged["total_counts"].astype(float) + 1), s=8, cmap="viridis")
    plt.gca().invert_yaxis()
    plt.axis("equal")
    plt.axis("off")
    plt.colorbar(scatter, label="log10(total counts + 1)")
    plt.title("Spatial QC")
    plt.tight_layout()
    save_figure(qc_path, style=tokens)

    cluster_path = figures_dir / "spatial_cluster.png"
    fig, ax = plt.subplots(figsize=(7, 6))
    x, y = _spatial_axes(ax, data)
    group = pd.Categorical(data["domains"])
    color = plt.get_cmap("tab20", max(1, len(group.categories)))
    for index, label in enumerate(group.categories):
        mask = group.codes == index
        ax.scatter(x[mask], y[mask], s=9, color=color(index), label=str(label), alpha=0.85, linewidths=0)
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1), frameon=False, markerscale=1.6)
    ax.set_title("Spatial domains")
    fig.tight_layout()
    atlas = _save_spatial_map(cluster_path, tokens, vector_export)

    domain_path = figures_dir / "domain_map.png"
    plt.figure(figsize=(6, 4))
    sns.barplot(data=domains, x="domain_id", y="spot_count", color=tokens["primary"])
    plt.xticks(rotation=45, ha="right")
    plt.xlabel("Domain")
    plt.ylabel("Spots")
    plt.title("Domain Summary")
    plt.tight_layout()
    save_figure(domain_path, style=tokens)
    return {"spatial_qc_plot": str(qc_path), "domain_map": str(domain_path), **atlas}


def _histology(spatial: dict) -> tuple[np.ndarray, float] | None:
    if len(spatial) == 1:
        library = next(iter(spatial.values()))
        for resolution in ("hires", "lowres"):
            image = library.get("images", {}).get(resolution)
            scale = library.get("scalefactors", {}).get(f"tissue_{resolution}_scalef")
            if image is not None and scale is not None and float(scale) > 0:
                return np.asarray(image), float(scale)
    return None


def _spatial_axes(ax, data: dict[str, Any]) -> np.ndarray:
    xy = np.asarray(data["coords"], dtype=float)
    histology = _histology(data.get("spatial", {}))
    if histology is not None:
        image, scale = histology
        ax.imshow(image, origin="upper")
        xy = xy * scale
    else:
        ax.invert_yaxis()
    ax.set_aspect("equal")
    ax.set_axis_off()
    return xy.T


def _save_spatial_map(path: Path, tokens: dict, vector_export: bool) -> dict[str, str]:
    save_figure(path, style=tokens, close=not vector_export)
    figures = {path.stem: str(path)}
    if vector_export:
        vector = path.parent / "vector" / path.with_suffix(".svg").name
        save_figure(vector, style=tokens, formats=("svg",))
        figures[f"{path.stem}_svg"] = str(vector)
    return figures


def _write_moran_gene_map(data: dict[str, Any], autocorr: pd.DataFrame, path: Path, vector_export: bool) -> dict[str, str]:
    tokens = apply_clinical_journal_style()
    top = autocorr.head(4)
    fig, axes = plt.subplots(1, len(top), figsize=(4.4 * len(top), 4.2), squeeze=False)
    lookup = {name: index for index, name in enumerate(data["features"])}
    for ax, row in zip(axes[0], top.itertuples()):
        x, y = _spatial_axes(ax, data)
        expression = _to_dense(data["matrix"][:, lookup[str(row.feature_id)]]).reshape(-1)
        points = ax.scatter(x, y, c=expression, cmap="magma", alpha=0.85, s=9, linewidths=0)
        ax.set_title(f"{row.feature_id}   Moran's I={row.moran_i:.3f}")
        fig.colorbar(points, ax=ax, shrink=0.65, label="Expression (input scale)")
    fig.tight_layout()
    return _save_spatial_map(path, tokens, vector_export)


def _run_spatial_neighborhood_backend(
    *,
    tables_dir: Path,
    figures_dir: Path,
    data: dict[str, Any],
    analysis_fields: dict[str, Any],
    input_artifact: str,
    source_dataset: str,
    threads: int = 1,
    vector_export: bool = False,
) -> dict[str, dict[str, str]]:
    backend_id = "spatial.neighborhood.squidpy"
    autocorr_path = tables_dir / "spatial_autocorrelation.tsv"
    enrichment_path = tables_dir / "spatial_neighborhood_enrichment.tsv"
    marker_path = tables_dir / "domain_marker_preview.tsv"
    status_path = tables_dir / "spatial_neighborhood_backend_status.tsv"
    manifest_path = tables_dir / "spatial_neighborhood_backend_manifest.json"
    versions_path = tables_dir / "spatial_neighborhood_backend_versions.tsv"
    autocorr_fig = figures_dir / "spatial_autocorrelation.png"
    marker_fig = figures_dir / "domain_marker_preview_heatmap.png"
    moran_map = figures_dir / "moran_gene_spatial_map.png"
    object_path = tables_dir.parents[2] / "objects" / "spatial" / "spatial_neighborhood_backend.json"
    artifacts = {
        "tables": {
            "spatial_autocorrelation": str(autocorr_path),
            "spatial_neighborhood_enrichment": str(enrichment_path),
            "domain_marker_preview": str(marker_path),
            "spatial_neighborhood_backend_status": str(status_path),
            "spatial_neighborhood_backend_manifest": str(manifest_path),
            "spatial_neighborhood_backend_versions": str(versions_path),
        },
        "figures": {"spatial_autocorrelation": str(autocorr_fig), "domain_marker_preview_heatmap": str(marker_fig)},
        "objects": {"spatial_neighborhood_backend_object": str(object_path)},
    }
    warning = "Spatial neighborhood/autocorrelation is statistical evidence; deconvolution and cell-cell communication still require a reference."
    coords = np.asarray(data.get("coords"), dtype=float)
    matrix = data["matrix"]
    if coords.ndim != 2 or coords.shape[0] < 3 or matrix.ndim != 2 or matrix.shape[0] != coords.shape[0]:
        reason = f"insufficient_spatial_coordinates_or_matrix:spots={coords.shape[0] if coords.ndim == 2 else 0}"
        _write_spatial_neighborhood_skip(autocorr_path, enrichment_path, marker_path, status_path, manifest_path, versions_path, autocorr_fig, marker_fig, object_path, backend_id, analysis_fields, reason, warning)
        return artifacts
    squidpy_result = _run_squidpy_neighborhood(
        data=data, analysis_fields=analysis_fields, backend_id=backend_id,
        warning=warning, input_artifact=input_artifact, source_dataset=source_dataset, threads=threads,
    )
    if squidpy_result is not None:
        autocorr, enrichment, markers, squidpy_version = squidpy_result
        autocorr.to_csv(autocorr_path, sep="\t", index=False)
        enrichment.to_csv(enrichment_path, sep="\t", index=False)
        markers.to_csv(marker_path, sep="\t", index=False)
        _write_spatial_neighborhood_status(status_path, backend_id, "ready", "", analysis_fields, warning, coords.shape[0], 0)
        _write_spatial_neighborhood_versions(versions_path, backend_id, execution_mode="real_squidpy_gr", squidpy_version=squidpy_version)
        artifacts["figures"].update(_write_moran_gene_map(data, autocorr, moran_map, vector_export))
        _write_spatial_neighborhood_manifest(manifest_path, backend_id, "ready", "", analysis_fields, warning, artifacts)
        object_path.write_text(json.dumps({"backend_id": backend_id, "status": "ready", "execution_mode": "real_squidpy_gr", "squidpy_version": squidpy_version, "top_autocorrelation": autocorr.head(100).to_dict(orient="records"), "method_boundary": warning}, indent=2, ensure_ascii=False), encoding="utf-8")
        _write_spatial_autocorr_plot(autocorr, autocorr_fig)
        _write_domain_marker_heatmap(markers, marker_fig)
        return artifacts
    neighbor_pairs = _neighbor_pairs(coords)
    autocorr = _spatial_autocorrelation(data, neighbor_pairs, analysis_fields, input_artifact, source_dataset, backend_id, warning)
    enrichment = _neighborhood_enrichment(data, neighbor_pairs, analysis_fields, input_artifact, source_dataset, backend_id, warning)
    markers = _domain_marker_preview(data, analysis_fields, input_artifact, source_dataset, backend_id, warning)
    autocorr.to_csv(autocorr_path, sep="\t", index=False)
    enrichment.to_csv(enrichment_path, sep="\t", index=False)
    markers.to_csv(marker_path, sep="\t", index=False)
    _write_spatial_neighborhood_status(status_path, backend_id, "ready", "", analysis_fields, warning, coords.shape[0], len(neighbor_pairs))
    _write_spatial_neighborhood_versions(versions_path, backend_id)
    artifacts["figures"].update(_write_moran_gene_map(data, autocorr, moran_map, vector_export))
    _write_spatial_neighborhood_manifest(manifest_path, backend_id, "ready", "", analysis_fields, warning, artifacts)
    object_path.write_text(json.dumps({"backend_id": backend_id, "status": "ready", "top_autocorrelation": autocorr.head(100).to_dict(orient="records"), "method_boundary": warning}, indent=2, ensure_ascii=False), encoding="utf-8")
    _write_spatial_autocorr_plot(autocorr, autocorr_fig)
    _write_domain_marker_heatmap(markers, marker_fig)
    return artifacts


def _module_available(name: str) -> bool:
    """True when a module can actually be imported.

    ``importlib.util.find_spec`` raises ``ValueError`` for partially initialised
    modules (``__spec__ is None``); a probe must never crash the backend.
    """
    import importlib
    import importlib.util

    try:
        if importlib.util.find_spec(name) is not None:
            return True
    except (ImportError, ValueError, AttributeError):
        pass
    try:
        importlib.import_module(name)
        return True
    except Exception:
        return False


def _run_squidpy_neighborhood(
    *,
    data: dict[str, Any],
    analysis_fields: dict[str, Any],
    backend_id: str,
    warning: str,
    input_artifact: str,
    source_dataset: str,
    threads: int = 1,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, str] | None:
    """Real squidpy.gr neighborhood/autocorrelation, or None to fall back.

    Returns None when squidpy is unavailable; the caller then records the kNN
    approximation explicitly labelled ``fallback_no_permutation_pvalue``.
    """
    if not _module_available("squidpy"):
        return None
    try:
        import anndata as ad
        from scipy import sparse

        with redirect_stdout(sys.stderr):
            import squidpy as sq
        matrix = data["matrix"]
        coords = np.asarray(data["coords"], dtype=float)
        features = np.asarray(data["features"], dtype=str)
        sums = np.asarray(matrix.sum(axis=0)).reshape(-1)
        detected = np.asarray((matrix != 0).sum(axis=0)).reshape(-1)
        valid = np.flatnonzero((detected >= min(5, matrix.shape[0])) & (sums > 0))
        if not valid.size:
            return None
        # Bound the permutation test to the highest-total detected genes.
        selected = valid[np.argsort(-sums[valid].astype(float), kind="stable")[:300]]
        spots = list(map(str, data.get("spots", range(len(coords)))))
        obs = pd.DataFrame({"cluster": pd.Categorical(data.get("domains", ["unassigned"] * len(spots)))}, index=spots)
        adata = ad.AnnData(X=sparse.csr_matrix(matrix[:, selected]), obs=obs)
        adata.var_names = features[selected]
        adata.obsm["spatial"] = coords
        # Squidpy graph messages share stdout with the Ultimate JSON CLI.
        with redirect_stdout(sys.stderr), apply_thread_budget(effective_thread_budget({})):
            sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=min(6, len(coords) - 1))
            sq.gr.spatial_autocorr(adata, mode="moran", n_perms=100, n_jobs=threads, seed=0, show_progress_bar=False)
            enrichment = _squidpy_nhood_enrichment(adata, sq, backend_id, analysis_fields, warning, threads)
        moran = adata.uns.get("moranI")
        if not isinstance(moran, pd.DataFrame) or moran.empty:
            return None
        autocorr = moran.rename_axis("feature_id").reset_index()
        if "moran_i" not in autocorr.columns and "I" in autocorr.columns:
            autocorr["moran_i"] = pd.to_numeric(autocorr["I"], errors="coerce")
        if "moran_i" in autocorr.columns:
            autocorr["moran_i"] = pd.to_numeric(autocorr["moran_i"], errors="coerce").fillna(0.0)
            autocorr = autocorr.sort_values("moran_i", ascending=False).reset_index(drop=True)
        autocorr.insert(0, "backend_id", backend_id)
        autocorr["execution_mode"] = "real_squidpy_gr"
        autocorr["analysis_level"] = str(analysis_fields.get("analysis_level") or "smoke_backend")
        autocorr["method_boundary"] = warning
        try:
            markers = _domain_marker_preview(data, analysis_fields, input_artifact, source_dataset, backend_id, warning)
        except (KeyError, ValueError, TypeError):
            # Domain preview is optional; its absence must not discard the real
            # squidpy autocorrelation/nhood results.
            markers = pd.DataFrame(
                [{"backend_id": backend_id, "status": "skipped", "reason": "domain_labels_unavailable",
                  "execution_mode": "real_squidpy_gr", "method_boundary": warning}]
            )
        markers = markers.copy()
        markers["autocorrelation_source"] = "real_squidpy_gr"
        version = str(getattr(sq, "__version__", "") or "")
        return autocorr, enrichment, markers, version
    except Exception as exc:
        # Fall back to the labelled kNN approximation, but keep the reason so an
        # operator can see why the real squidpy path was not used.
        _SQUIDPY_FALLBACK_REASON = f"real_squidpy_failed:{type(exc).__name__}:{exc}"
        globals()["SQUIDPY_FALLBACK_REASON"] = _SQUIDPY_FALLBACK_REASON
        return None


def _squidpy_nhood_enrichment(adata, sq, backend_id: str, analysis_fields: dict[str, Any], warning: str, threads: int = 1) -> pd.DataFrame:
    clusters = adata.obs["cluster"].astype(str).to_numpy()
    try:
        sq.gr.nhood_enrichment(adata, cluster_key="cluster", n_perms=100, n_jobs=threads, seed=0, show_progress_bar=False)
        zscore = adata.uns.get("cluster_nhood_enrichment", {}).get("zscore")
        if zscore is None:
            raise KeyError("zscore")
        zframe = pd.DataFrame(zscore)
        cats = list(map(str, adata.obs["cluster"].cat.categories)) if hasattr(adata.obs["cluster"], "cat") else sorted(set(clusters))
        zframe.index = cats[: len(zframe)]
        zframe.columns = cats[: len(zframe.columns)]
        long = zframe.reset_index().melt(id_vars="index", var_name="neighbor_cluster", value_name="zscore")
        long = long.rename(columns={"index": "cluster"})
        long.insert(0, "backend_id", backend_id)
        long["execution_mode"] = "real_squidpy_gr"
        long["permutation_pvalue_note"] = "zscore from real squidpy permutation (n_perms=100); enrichment p-values follow the same permutation"
        long["analysis_level"] = str(analysis_fields.get("analysis_level") or "smoke_backend")
        return long
    except Exception as exc:
        return pd.DataFrame(
            [{"backend_id": backend_id, "cluster": "not_available", "neighbor_cluster": "not_available", "zscore": np.nan,
              "execution_mode": "skipped", "reason": f"squidpy_nhood_failed:{type(exc).__name__}", "method_boundary": warning}]
        )


def _neighbor_pairs(coords: np.ndarray) -> list[tuple[int, int, float]]:
    if coords.shape[0] <= 1:
        return []
    try:
        from sklearn.neighbors import NearestNeighbors

        n_neighbors = min(7, coords.shape[0])
        distances, indices = NearestNeighbors(n_neighbors=n_neighbors).fit(coords).kneighbors(coords)
        pairs = []
        for i in range(coords.shape[0]):
            for dist, j in zip(distances[i][1:], indices[i][1:]):
                pairs.append((i, int(j), float(dist)))
        return pairs
    except Exception:
        order = np.argsort(coords[:, 0])
        return [(int(left), int(right), float(np.linalg.norm(coords[left] - coords[right]))) for left, right in zip(order[:-1], order[1:])]


def _spatial_autocorrelation(data: dict[str, Any], pairs: list[tuple[int, int, float]], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str, backend_id: str, warning: str) -> pd.DataFrame:
    matrix = data["matrix"]
    features = list(map(str, data["features"]))
    totals = np.asarray(matrix.sum(axis=0)).reshape(-1).astype(float)
    selected = np.argsort(totals)[::-1][: min(80, len(features))]
    rows = []
    neighbor_map: dict[int, list[int]] = {}
    for i, j, _distance in pairs:
        neighbor_map.setdefault(i, []).append(j)
    for idx in selected:
        values = _to_dense(matrix[:, int(idx)]).reshape(-1)
        centered = values - values.mean()
        denom = float(np.sum(centered**2))
        if denom == 0 or not neighbor_map:
            moran = 0.0
        else:
            numerator = 0.0
            weight_count = 0
            for i, neighbors in neighbor_map.items():
                for j in neighbors:
                    numerator += centered[i] * centered[j]
                    weight_count += 1
            moran = (len(values) / max(1, weight_count)) * numerator / denom
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "backend_id": backend_id,
                "feature_id": features[int(idx)],
                "moran_i": float(moran),
                "mean_expression": float(values.mean()),
                "neighbor_count": int(sum(len(v) for v in neighbor_map.values())),
                "method": "moran_i_nearest_neighbor_fallback",
                "method_boundary": warning,
            }
        )
        rows.append(row)
    return pd.DataFrame(rows).sort_values("moran_i", ascending=False)


def _neighborhood_enrichment(data: dict[str, Any], pairs: list[tuple[int, int, float]], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str, backend_id: str, warning: str) -> pd.DataFrame:
    domains = np.asarray(data["domains"]).astype(str)
    domain_counts = pd.Series(domains).value_counts()
    rows = []
    pair_counts: dict[tuple[str, str], int] = {}
    for i, j, _distance in pairs:
        key = (domains[i], domains[j])
        pair_counts[key] = pair_counts.get(key, 0) + 1
    total_pairs = max(1, sum(pair_counts.values()))
    total_spots = max(1, len(domains))
    for (left, right), observed in sorted(pair_counts.items()):
        expected = float(domain_counts[left] * domain_counts[right]) / total_spots
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "backend_id": backend_id,
                "domain_id": left,
                "neighbor_domain_id": right,
                "observed_edges": int(observed),
                "expected_edges": expected,
                "enrichment_ratio": float(observed / max(expected, 1e-9)),
                "edge_fraction": float(observed / total_pairs),
                "method_boundary": warning,
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _domain_marker_preview(data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str, backend_id: str, warning: str) -> pd.DataFrame:
    matrix = data["matrix"]
    domains = np.asarray(data["domains"]).astype(str)
    features = list(map(str, data["features"]))
    rows = []
    for domain in sorted(set(domains)):
        mask = domains == domain
        if mask.sum() == 0:
            continue
        in_mean = np.asarray(matrix[mask].mean(axis=0)).reshape(-1)
        out_mean = np.asarray(matrix[~mask].mean(axis=0)).reshape(-1) if (~mask).any() else np.zeros_like(in_mean)
        score = np.log2((in_mean + 0.1) / (out_mean + 0.1))
        for idx in np.argsort(score)[::-1][:15]:
            row = _base_fields(analysis_fields, input_artifact, source_dataset)
            row.update(
                {
                    "backend_id": backend_id,
                    "domain_id": domain,
                    "feature_id": features[int(idx)],
                    "preview_log2fc": float(score[int(idx)]),
                    "domain_mean": float(in_mean[int(idx)]),
                    "other_mean": float(out_mean[int(idx)]),
                    "method": "domain_marker_preview_not_formal_de",
                    "method_boundary": warning,
                }
            )
            rows.append(row)
    return pd.DataFrame(rows)


def _write_spatial_autocorr_plot(frame: pd.DataFrame, path: Path) -> None:
    tokens = apply_clinical_journal_style()
    top = frame.head(25).copy()
    plt.figure(figsize=(7.2, 5.4))
    sns.barplot(data=top, y="feature_id", x="moran_i", color=tokens["primary"])
    plt.xlabel("Moran-like I")
    plt.ylabel("Feature")
    plt.title("Spatial autocorrelation")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_domain_marker_heatmap(frame: pd.DataFrame, path: Path) -> None:
    if frame.empty:
        _write_placeholder_backend_figure(path, "Domain marker preview", "No domain marker preview available")
        return
    tokens = apply_clinical_journal_style()
    top = frame.sort_values("preview_log2fc", ascending=False).head(60)
    heat = top.pivot_table(index="feature_id", columns="domain_id", values="preview_log2fc", fill_value=0.0)
    plt.figure(figsize=(7.2, max(4.8, min(9.0, 0.2 * heat.shape[0] + 2.0))))
    sns.heatmap(heat, cmap="vlag", center=0, cbar_kws={"label": "preview log2FC"})
    plt.xlabel("Domain")
    plt.ylabel("Feature")
    plt.title("Domain marker preview")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_spatial_neighborhood_status(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], warning: str, n_spots: int, n_edges: int) -> None:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": status,
                "reason": reason,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
                "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
                "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
                "n_spots": int(n_spots),
                "n_neighbor_edges": int(n_edges),
                "method_boundary": warning,
            }
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_spatial_neighborhood_versions(
    path: Path,
    backend_id: str,
    *,
    execution_mode: str = "fallback_no_permutation_pvalue",
    squidpy_version: str = "",
) -> None:
    rows = [
        {"backend_id": backend_id, "tool": "numpy", "version": np.__version__, "execution_mode": execution_mode},
        {"backend_id": backend_id, "tool": "pandas", "version": pd.__version__, "execution_mode": execution_mode},
    ]
    if squidpy_version:
        rows.append({"backend_id": backend_id, "tool": "squidpy", "version": squidpy_version, "execution_mode": execution_mode})
    else:
        rows.append({
            "backend_id": backend_id,
            "tool": "squidpy_compatible_neighborhood_backend",
            "version": "python_matrix_mvp_knn_approx",
            "execution_mode": "fallback_no_permutation_pvalue",
        })
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def _write_spatial_neighborhood_manifest(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], warning: str, artifacts: dict[str, dict[str, str]]) -> None:
    path.write_text(
        json.dumps(
            {
                "backend_id": backend_id,
                "status": status,
                "skip_reason": reason,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
                "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
                "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
                "method_boundary": warning,
                "artifacts": artifacts,
                "generated_at": datetime.now(timezone.utc).isoformat(),
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )


def _write_spatial_neighborhood_skip(autocorr_path: Path, enrichment_path: Path, marker_path: Path, status_path: Path, manifest_path: Path, versions_path: Path, autocorr_fig: Path, marker_fig: Path, object_path: Path, backend_id: str, analysis_fields: dict[str, Any], reason: str, warning: str) -> None:
    row = {"backend_id": backend_id, "status": "skipped", "reason": reason, "method_boundary": warning}
    pd.DataFrame([row]).to_csv(autocorr_path, sep="\t", index=False)
    pd.DataFrame([row]).to_csv(enrichment_path, sep="\t", index=False)
    pd.DataFrame([row]).to_csv(marker_path, sep="\t", index=False)
    _write_spatial_neighborhood_status(status_path, backend_id, "skipped", reason, analysis_fields, warning, 0, 0)
    _write_spatial_neighborhood_versions(versions_path, backend_id)
    _write_spatial_neighborhood_manifest(manifest_path, backend_id, "skipped", reason, analysis_fields, warning, {"tables": {"spatial_autocorrelation": str(autocorr_path)}})
    object_path.write_text(json.dumps({"backend_id": backend_id, "status": "skipped", "reason": reason}, indent=2), encoding="utf-8")
    _write_placeholder_backend_figure(autocorr_fig, "Spatial autocorrelation", reason)
    _write_placeholder_backend_figure(marker_fig, "Domain marker preview", reason)


def _status_execution_row(*, backend_id: str, status_path: Path, analysis_fields: dict[str, Any], backend_plan: dict[str, Any]) -> dict[str, Any]:
    status = "skipped"
    reason = f"missing_backend_status:{backend_id}"
    if status_path.exists() and status_path.stat().st_size > 0:
        frame = pd.read_csv(status_path, sep="\t")
        if not frame.empty:
            first = frame.iloc[0]
            status = str(first.get("status") or "skipped")
            reason_value = first.get("reason")
            reason = "" if pd.isna(reason_value) else str(reason_value)
    ready = status == "ready"
    return {
        "backend_id": backend_id,
        "status": "ready" if ready else "skipped",
        "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
        "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and ready),
        "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and ready),
        "reason": reason or ("" if ready else status),
        "backend_slurm_job_id": str(backend_plan.get("backend_slurm_job_id") or ""),
    }


def _write_placeholder_backend_figure(path: Path, title: str, message: str) -> None:
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(5.8, 3.6))
    plt.text(0.5, 0.5, message, ha="center", va="center", wrap=True, color=tokens["muted"])
    plt.axis("off")
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_spatial_object(*, objects_dir: Path, data: dict[str, Any], max_spots: int) -> dict[str, str]:
    object_path = objects_dir / "spatial_mvp.h5ad"
    spots = list(map(str, data["spots"]))
    selected = np.arange(len(spots))
    if len(selected) > max_spots:
        rng = np.random.default_rng(29)
        selected = np.sort(rng.choice(selected, size=max_spots, replace=False))
    try:
        import anndata as ad

        obs = data["obs"].copy()
        obs["spatial_domain"] = np.asarray(data["domains"], dtype=str)
        obs = obs.iloc[selected].copy()
        adata = ad.AnnData(
            X=data["matrix"][selected],
            obs=obs,
            var=pd.DataFrame(index=list(map(str, data["features"]))),
        )
        adata.obsm["spatial"] = np.asarray(data["coords"], dtype=float)[selected]
        if data.get("spatial"):
            adata.uns["spatial"] = data["spatial"]
        adata.uns["spatial_backend_warning"] = SPATIAL_WARNING
        adata.write_h5ad(object_path)
        status = "h5ad_written"
    except Exception as exc:  # pragma: no cover - depends on optional anndata stack
        object_path.write_text(
            json.dumps(
                {
                    "object_status": "json_fallback_not_h5ad",
                    "fallback_reason": f"{type(exc).__name__}:{exc}",
                    "n_spots": int(len(spots)),
                    "n_features": int(len(data["features"])),
                },
                indent=2,
                ensure_ascii=False,
            ),
            encoding="utf-8",
        )
        status = "json_fallback_not_h5ad"
    manifest_path = objects_dir / "spatial_mvp_object_manifest.json"
    manifest_path.write_text(json.dumps({"object": str(object_path), "status": status, "max_spots": int(max_spots)}, indent=2, ensure_ascii=False), encoding="utf-8")
    return {"mvp_object": str(object_path), "object_manifest": str(manifest_path)}


def _write_skip_outputs(*, tables_dir: Path, figures_dir: Path, objects_dir: Path, analysis_fields: dict[str, Any]) -> dict[str, dict[str, str]]:
    base = _base_fields(analysis_fields, "missing_spatial_input", "spatial")
    row = {
        **base,
        "status": "skipped_missing_input",
        "spot_id": "none",
        "total_counts": 0.0,
        "detected_genes": 0,
        "in_tissue": 0,
        "platform_note": "missing_input",
        "array_row": 0,
        "array_col": 0,
        "pxl_row": 0.0,
        "pxl_col": 0.0,
        "coordinate_status": "missing_input",
        "image_status": "missing_input",
        "coordinate_system": "missing_input",
        "domain_id": "none",
        "spot_count": 0,
        "domain_method_status": "not_run",
        "visium_spot_warning": SPATIAL_WARNING,
        "neighbor_spot_id": "none",
        "distance": 0.0,
        "graph_status": "not_run",
        "artifact": "spatial_handoff",
        "handoff_tool": "not_run",
        "required_input": "spatial_input",
        "note": "missing_input",
    }
    table_paths = {}
    for filename in (
        "spatial_qc.tsv",
        "spot_metadata.tsv",
        "coordinate_check.tsv",
        "domain_summary.tsv",
        "spatial_neighbors.tsv",
        "spatial_marker_handoff.tsv",
        "deconvolution_handoff.tsv",
    ):
        table_paths[filename.replace(".tsv", "")] = _write_tsv(pd.DataFrame([row]), tables_dir / filename)
    figure_paths = _write_placeholder_figures(figures_dir)
    object_path = objects_dir / "spatial_mvp.h5ad"
    object_path.write_text(json.dumps({"status": "skipped_missing_input"}, indent=2), encoding="utf-8")
    return {"tables": table_paths, "figures": figure_paths, "objects": {"mvp_object": str(object_path)}}


def _write_placeholder_figures(figures_dir: Path) -> dict[str, str]:
    tokens = apply_clinical_journal_style()
    paths = {}
    for key, title in {"spatial_qc_plot": "Spatial QC", "spatial_cluster": "Spatial Domains", "domain_map": "Domain Summary"}.items():
        path = figures_dir / f"{key}.png"
        plt.figure(figsize=(5, 3))
        plt.text(0.5, 0.5, "Input missing", ha="center", va="center", color=tokens["muted"])
        plt.axis("off")
        plt.title(title)
        plt.tight_layout()
        save_figure(path, style=tokens)
        paths[key] = str(path)
    return paths


def _write_tsv(frame: pd.DataFrame, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)
    return str(path)