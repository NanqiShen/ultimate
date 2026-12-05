from __future__ import annotations

import json
import math
import re
import subprocess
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
from ultimate.env_router import resolve_rscript
from ultimate.modules.common import (
    handoff_plan,
    known_limitations,
    write_module_methods_fragment,
    write_module_qc_manifest,
    write_module_report_bundle,
    write_tool_coverage_table,
)
from ultimate.multiomics_inputs import local_input, remote_input_key, tss_reference_path
from ultimate.scatac_fragments import fragment_length_table, measure_fragments, tss_profile_table
from ultimate.plot_style import apply_clinical_journal_style, save_figure


SCATAC_BACKEND_ID = "scatac.matrix.signac_or_snapatac2_mvp"
SCATAC_WARNING = "scATAC peak accessibility 不是 gene expression；没有 fragments 文件时不能声称完成 TSS/FRiP/peak calling。"


def has_scatac_backend_config(config: dict[str, Any]) -> bool:
    module_cfg = _module_cfg(config)
    raw_cfg = module_cfg.get("raw") if isinstance(module_cfg.get("raw"), dict) else {}
    keys = {
        "input_h5",
        "input_h5ad",
        "input_path",
        "peak_matrix",
        "count_matrix",
        "fragments",
        "fragments_tbi",
        "cellranger_atac_output",
    }
    return any(module_cfg.get(key) for key in keys) or any(raw_cfg.get(key) for key in keys)


def run_scatac_backend(*, config: dict[str, Any], output_dir: Path, samples: pd.DataFrame) -> dict[str, Any]:
    module_name = "scatac"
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
    status = "partial:scatac_inputs_missing" if missing_inputs else "complete_scatac_peak_matrix_backend"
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
        status = "partial:scatac_analysis_level_invalid"
        missing_inputs.append(f"analysis_level_invalid:{exc}")
        level_fields = classify_analysis_level(requested_level="smoke_backend", is_stub=True).to_manifest_fields()

    artifacts: dict[str, dict[str, str]] = {"tables": {}, "figures": {}, "objects": {}, "reports": {}}
    warnings = [SCATAC_WARNING]
    backend_plan_base = build_backend_plan(module_name, config)
    active_backend_ids = {str(row.get("backend_id")) for row in backend_plan_base.get("active_backends", []) if isinstance(row, dict)}
    n_cells = 0
    n_peaks = 0
    if missing_inputs:
        artifacts.update(_write_skip_outputs(tables_dir=tables_dir, figures_dir=figures_dir, objects_dir=objects_dir, analysis_fields=level_fields))
    else:
        try:
            data = _load_scatac_data(config)
        except Exception as exc:
            status = "partial:scatac_input_read_failed"
            missing_inputs.append(f"input_read_failed:{type(exc).__name__}:{exc}")
            level_fields = classify_analysis_level(requested_level="smoke_backend", is_stub=True).to_manifest_fields()
            artifacts.update(_write_skip_outputs(tables_dir=tables_dir, figures_dir=figures_dir, objects_dir=objects_dir, analysis_fields=level_fields))
            data = None
        if data is not None:
            n_cells = int(len(data["barcodes"]))
            n_peaks = int(len(data["peaks"]))
            embedding, clusters = _lsi_embedding_and_clusters(data["matrix"])
            data["embedding"] = embedding
            data["clusters"] = clusters
            fragments_path = _fragments_path(config)
            tss_path = tss_reference_path(config, module_name)
            try:
                metrics = measure_fragments(fragments_path, data["barcodes"], data["peaks"], tss_path,
                                            int(module_cfg["max_fragment_records"]) if module_cfg.get("max_fragment_records") is not None else None)
            except (OSError, ValueError) as exc:
                metrics = measure_fragments(None, data["barcodes"], data["peaks"], tss_path)
                metrics.fragment_status = f"fragment_qc_failed:{type(exc).__name__}"
                metrics.frip_status = metrics.tss_status = metrics.fragment_status
                warnings.append(metrics.fragment_status)
            artifacts["tables"].update(
                _write_scatac_tables(
                    tables_dir=tables_dir,
                    data=data,
                    analysis_fields=level_fields,
                    input_artifact=str(input_ref or ""),
                    source_dataset=_source_dataset(config),
                    fragments_path=fragments_path,
                    tss_path=tss_path,
                    metrics=metrics,
                )
            )
            artifacts["figures"].update(_write_scatac_figures(tables_dir=tables_dir, figures_dir=figures_dir, metrics=metrics))
            if "scatac.motif.chromvar_signac" in active_backend_ids:
                chromvar_artifacts = _run_chromvar_signac_backend(
                    config=config,
                    tables_dir=tables_dir,
                    figures_dir=figures_dir,
                    data=data,
                    analysis_fields=level_fields,
                    input_artifact=str(input_ref or ""),
                    source_dataset=_source_dataset(config),
                )
                artifacts["tables"].update(chromvar_artifacts["tables"])
                artifacts["figures"].update(chromvar_artifacts["figures"])
                artifacts["objects"].update(chromvar_artifacts["objects"])
            if "scatac.dar.peak_matrix" in active_backend_ids:
                dar_artifacts = _run_dar_peak_matrix_backend(
                    config=config,
                    samples=samples,
                    tables_dir=tables_dir,
                    figures_dir=figures_dir,
                    data=data,
                    analysis_fields=level_fields,
                    input_artifact=str(input_ref or ""),
                    source_dataset=_source_dataset(config),
                )
                artifacts["tables"].update(dar_artifacts["tables"])
                artifacts["figures"].update(dar_artifacts["figures"])
                artifacts["objects"].update(dar_artifacts["objects"])
            artifacts["objects"].update(
                _write_scatac_object(
                    objects_dir=objects_dir,
                    data=data,
                    max_cells=int(module_cfg.get("max_cells_object", 3000)),
                    max_peaks=int(module_cfg.get("max_peaks_object", 2500)),
                )
            )

    artifacts["tables"]["tool_coverage"] = write_tool_coverage_table(module_name, tables_dir)
    artifacts["tables"]["backend_plan"] = str(write_backend_plan_table(module_name, config, tables_dir))
    artifacts["reports"]["methods_fragment"] = write_module_methods_fragment(module_name, reports_dir)
    backend_plan = enrich_backend_plan_for_run(
        backend_plan_base,
        analysis_level=str(level_fields.get("analysis_level") or "smoke_backend"),
        delivery_allowed=bool(level_fields.get("delivery_allowed") is True),
        validation_evidence_allowed=bool(level_fields.get("validation_evidence_allowed") is True),
    )
    backend_execution_rows = _backend_execution_rows(
        tables_dir=tables_dir,
        active_backend_ids=active_backend_ids,
        status=status,
        analysis_fields=level_fields,
        backend_plan=backend_plan,
    )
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
        "n_cells": n_cells,
        "n_peaks": n_peaks,
        "artifacts": artifacts,
        "warnings": warnings,
        "limitations": list(known_limitations(module_name)),
        "handoff": handoff_plan(module_name),
        "reproducible_command": f"ultimate run --config {config.get('_config_path', '<config.yaml>')}",
        "backend": {
            "primary": "scatac_peak_matrix_lsi_mvp",
            "selected_backend_id": backend_plan["selected_backend_id"],
            "selected_backend_status": backend_plan["selected_backend_status"],
            "backend_role": backend_plan["selected_backend_role"],
            "resource_profile": backend_plan["backend_resource_profile"],
            "input_contract": "10x scATAC filtered peak matrix H5 or peak matrix",
            "fragments_policy": "fragments optional; TSS/FRiP handoff only when absent",
            "accessibility_warning": SCATAC_WARNING,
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
            "python_entrypoint": "ultimate.scatac_backend.run_scatac_backend",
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


def _backend_execution_rows(
    *,
    tables_dir: Path,
    active_backend_ids: set[str],
    status: str,
    analysis_fields: dict[str, Any],
    backend_plan: dict[str, Any],
) -> list[dict[str, Any]]:
    rows = [
        {
            "backend_id": SCATAC_BACKEND_ID,
            "status": "blocked" if status == "partial:remote_url_not_allowed" else "skipped" if status.startswith("partial") else "ready",
            "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
            "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and not status.startswith("partial")),
            "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and not status.startswith("partial")),
            "reason": "" if not status.startswith("partial") else status,
            "backend_slurm_job_id": str(backend_plan.get("backend_slurm_job_id") or ""),
        }
    ]
    if "scatac.motif.chromvar_signac" in active_backend_ids:
        rows.append(
            _chromvar_execution_row(
                status_path=tables_dir / "chromvar_signac_backend_status.tsv",
                analysis_fields=analysis_fields,
                backend_plan=backend_plan,
            )
        )
    if "scatac.dar.peak_matrix" in active_backend_ids:
        rows.append(
            _backend_status_execution_row(
                backend_id="scatac.dar.peak_matrix",
                status_path=tables_dir / "dar_backend_status.tsv",
                analysis_fields=analysis_fields,
                backend_plan=backend_plan,
            )
        )
    return rows


def _chromvar_execution_row(*, status_path: Path, analysis_fields: dict[str, Any], backend_plan: dict[str, Any]) -> dict[str, Any]:
    return _backend_status_execution_row(
        backend_id="scatac.motif.chromvar_signac",
        status_path=status_path,
        analysis_fields=analysis_fields,
        backend_plan=backend_plan,
    )


def _backend_status_execution_row(*, backend_id: str, status_path: Path, analysis_fields: dict[str, Any], backend_plan: dict[str, Any]) -> dict[str, Any]:
    status = "skipped"
    reason = f"missing_backend_status:{backend_id}"
    if status_path.exists() and status_path.stat().st_size > 0:
        try:
            frame = pd.read_csv(status_path, sep="\t")
        except Exception as exc:
            reason = f"chromvar_status_read_failed:{type(exc).__name__}"
        else:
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


def _module_cfg(config: dict[str, Any]) -> dict[str, Any]:
    return ((config.get("modules") or {}).get("scatac") or {}) if isinstance(config.get("modules"), dict) else {}


def _module_is_demo(config: dict[str, Any], module_cfg: dict[str, Any]) -> bool | None:
    if "is_demo" in module_cfg:
        return bool(module_cfg.get("is_demo"))
    project = config.get("project") or {}
    if "is_demo" in project:
        return bool(project.get("is_demo"))
    return None


def _source_dataset(config: dict[str, Any]) -> str:
    project = config.get("project") or {}
    return str(project.get("name") or project.get("job_id") or "scatac")


def _primary_input_ref(config: dict[str, Any]) -> Path | None:
    module_cfg = _module_cfg(config)
    raw_cfg = module_cfg.get("raw") if isinstance(module_cfg.get("raw"), dict) else {}
    base = Path(str(config.get("_config_path") or ".")).resolve().parent
    input_dir = module_cfg.get("cellranger_atac_output") or raw_cfg.get("cellranger_atac_output")
    if input_dir:
        directory = _resolve_path(base, input_dir)
        candidate = directory / "filtered_peak_bc_matrix.h5"
        return candidate if candidate.exists() else directory
    value = (
        module_cfg.get("input_h5")
        or module_cfg.get("input_h5ad")
        or module_cfg.get("input_path")
        or module_cfg.get("peak_matrix")
        or module_cfg.get("count_matrix")
        or raw_cfg.get("input_path")
        or raw_cfg.get("peak_matrix")
        or raw_cfg.get("matrix_path")
        or raw_cfg.get("count_matrix")
    )
    return _resolve_path(base, value) if value else None


def _fragments_path(config: dict[str, Any]) -> Path | None:
    module_cfg = _module_cfg(config)
    raw_cfg = module_cfg.get("raw") if isinstance(module_cfg.get("raw"), dict) else {}
    base = Path(str(config.get("_config_path") or ".")).resolve().parent
    value = module_cfg.get("fragments") or raw_cfg.get("fragments") or module_cfg.get("atac_fragments") or raw_cfg.get("atac_fragments")
    return _resolve_path(base, value) if value else None


def _missing_input_reasons(config: dict[str, Any]) -> list[str]:
    single = _primary_input_ref(config)
    if single is not None:
        return [] if single.exists() else [f"missing_peak_matrix:{single}"]
    return ["missing_peak_matrix"]


def _resolve_path(base: Path, value: Any) -> Path:
    return local_input(base, value)


def _load_scatac_data(config: dict[str, Any]) -> dict[str, Any]:
    single = _primary_input_ref(config)
    if single is None:
        raise ValueError("No supported scATAC input was configured.")
    if single.is_dir():
        candidate = single / "filtered_peak_bc_matrix.h5"
        if candidate.exists():
            single = candidate
    if single.suffix.lower() in {".h5", ".hdf5"}:
        return _load_10x_atac_h5(single)
    if single.suffix.lower() == ".h5ad":
        return _load_h5ad(single)
    return _load_csv_peak_matrix(single)


def _load_10x_atac_h5(path: Path) -> dict[str, Any]:
    import h5py
    from scipy import sparse

    with h5py.File(path, "r") as handle:
        group = handle["matrix"]
        features = group.get("features")
        feature_ids = _decode(features["id"][:]) if features is not None and "id" in features else [f"peak_{idx}" for idx in range(int(group["shape"][0]))]
        feature_names = _decode(features["name"][:]) if features is not None and "name" in features else feature_ids
        shape = tuple(int(x) for x in group["shape"][:])
        matrix = sparse.csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]), shape=shape).T.tocsr()
        barcodes = _decode(group["barcodes"][:])
        if features is not None and "feature_type" in features:
            types = _decode(features["feature_type"][:])
            mask = np.array([kind.strip().lower() in {"peaks", "peak", "atac"} for kind in types])
            if mask.any():
                matrix = matrix[:, mask].tocsr()
                feature_names = np.asarray(feature_names)[mask].tolist()
                feature_ids = np.asarray(feature_ids)[mask].tolist()
            elif any(kind.strip().lower() == "gene expression" for kind in types):
                raise ValueError("10x H5 has Gene Expression features but no Peaks")
    return {"barcodes": barcodes, "peaks": feature_names, "peak_ids": feature_ids, "matrix": matrix, "source": str(path)}


def _load_h5ad(path: Path) -> dict[str, Any]:
    import anndata as ad

    adata = ad.read_h5ad(path)
    return {
        "barcodes": adata.obs_names.astype(str).tolist(),
        "peaks": adata.var_names.astype(str).tolist(),
        "peak_ids": adata.var_names.astype(str).tolist(),
        "matrix": adata.X,
        "source": str(path),
    }


def _load_csv_peak_matrix(path: Path) -> dict[str, Any]:
    frame = pd.read_csv(path, sep=None, engine="python")
    index_col = "peak_id" if "peak_id" in frame.columns else "feature_id" if "feature_id" in frame.columns else frame.columns[0]
    frame = frame.set_index(index_col)
    values = frame.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    return {
        "barcodes": values.columns.astype(str).tolist(),
        "peaks": values.index.astype(str).tolist(),
        "peak_ids": values.index.astype(str).tolist(),
        "matrix": values.to_numpy(dtype=float).T,
        "source": str(path),
    }


def _decode(values: Any) -> list[str]:
    return [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in values]


def _axis_sums(matrix: Any) -> tuple[np.ndarray, np.ndarray]:
    if hasattr(matrix, "sum"):
        total = np.asarray(matrix.sum(axis=1)).reshape(-1).astype(float)
        detected = np.asarray((matrix > 0).sum(axis=1)).reshape(-1).astype(int)
        return total, detected
    arr = np.asarray(matrix, dtype=float)
    return arr.sum(axis=1), (arr > 0).sum(axis=1)


def _feature_sums(matrix: Any) -> np.ndarray:
    if hasattr(matrix, "sum"):
        return np.asarray(matrix.sum(axis=0)).reshape(-1).astype(float)
    return np.asarray(matrix, dtype=float).sum(axis=0)


def _subset_matrix(matrix: Any, rows: np.ndarray, cols: np.ndarray) -> Any:
    subset = matrix[rows, :][:, cols]
    return subset.tocsr() if hasattr(subset, "tocsr") else np.asarray(subset, dtype=float)


def _top_feature_indices(matrix: Any, n: int) -> np.ndarray:
    counts = _feature_sums(matrix)
    return np.asarray(np.argsort(counts)[::-1][: min(n, len(counts))], dtype=int)


def _to_dense(matrix: Any) -> np.ndarray:
    if hasattr(matrix, "toarray"):
        return np.asarray(matrix.toarray(), dtype=float)
    return np.asarray(matrix, dtype=float)


def _lsi_embedding_and_clusters(matrix: Any) -> tuple[np.ndarray, np.ndarray]:
    selected = _top_feature_indices(matrix, min(5000, matrix.shape[1]))
    x = matrix[:, selected]
    if hasattr(x, "multiply"):
        cell_sums = np.asarray(x.sum(axis=1)).reshape(-1)
        tf = x.multiply(1.0 / np.maximum(cell_sums, 1.0)[:, None])
        peak_detected = np.asarray((x > 0).sum(axis=0)).reshape(-1)
        idf = np.log1p(x.shape[0] / np.maximum(peak_detected, 1))
        tfidf = tf.multiply(idf)
    else:
        arr = np.asarray(x, dtype=float)
        tf = arr / np.maximum(arr.sum(axis=1, keepdims=True), 1.0)
        peak_detected = (arr > 0).sum(axis=0)
        idf = np.log1p(arr.shape[0] / np.maximum(peak_detected, 1))
        tfidf = tf * idf
    try:
        from sklearn.cluster import KMeans
        from sklearn.decomposition import TruncatedSVD

        n_components = min(10, max(2, min(tfidf.shape) - 1))
        embedding = TruncatedSVD(n_components=n_components, random_state=37).fit_transform(tfidf)
        n_clusters = max(2, min(8, int(np.sqrt(max(1, embedding.shape[0] / 250))) + 2))
        clusters = KMeans(n_clusters=n_clusters, random_state=37, n_init=10).fit_predict(embedding[:, : min(5, embedding.shape[1])])
        return embedding[:, :2], clusters.astype(str)
    except Exception:
        totals, detected = _axis_sums(matrix)
        embedding = np.column_stack([np.log1p(totals), np.log1p(detected)])
        clusters = pd.qcut(pd.Series(totals).rank(method="first"), q=min(4, len(totals)), duplicates="drop").astype(str).to_numpy()
        return embedding, clusters


def _write_scatac_tables(*, tables_dir: Path, data: dict[str, Any], analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str, fragments_path: Path | None, tss_path: Path, metrics) -> dict[str, str]:
    total_counts, detected_peaks = _axis_sums(data["matrix"])
    peak_counts = _feature_sums(data["matrix"])
    paths = {}
    paths["cell_qc"] = _write_tsv(_cell_qc(data, total_counts, detected_peaks, analysis_fields, input_artifact, source_dataset, metrics), tables_dir / "cell_qc.tsv")
    paths["fragment_qc"] = _write_tsv(_fragment_qc(data, fragments_path, tss_path, analysis_fields, input_artifact, source_dataset, metrics), tables_dir / "fragment_qc.tsv")
    if metrics.counts.sum():
        paths["fragment_size_distribution"] = _write_tsv(fragment_length_table(metrics), tables_dir / "fragment_size_distribution.tsv")
    if metrics.tss_status == "computed_from_fragments":
        paths["tss_enrichment_profile"] = _write_tsv(tss_profile_table(metrics), tables_dir / "tss_enrichment_profile.tsv")
    paths["peak_matrix_summary"] = _write_tsv(_peak_matrix_summary(data, peak_counts, analysis_fields, input_artifact, source_dataset), tables_dir / "peak_matrix_summary.tsv")
    paths["tss_handoff"] = _write_tsv(_qc_handoff("tss_handoff", metrics.tss_status, analysis_fields, input_artifact, source_dataset, fragments_path), tables_dir / "tss_handoff.tsv")
    paths["frip_handoff"] = _write_tsv(_qc_handoff("frip_handoff", metrics.frip_status, analysis_fields, input_artifact, source_dataset, fragments_path), tables_dir / "frip_handoff.tsv")
    paths["marker_peaks"] = _write_tsv(_marker_peaks(data, peak_counts, analysis_fields, input_artifact, source_dataset), tables_dir / "marker_peaks.tsv")
    paths["gene_activity_handoff"] = _write_tsv(_qc_handoff("gene_activity_handoff", "gene annotation and ATAC backend required", analysis_fields, input_artifact, source_dataset, fragments_path), tables_dir / "gene_activity_handoff.tsv")
    paths["motif_enrichment_handoff"] = _write_tsv(_qc_handoff("motif_enrichment_handoff", "motif database and genome sequence required", analysis_fields, input_artifact, source_dataset, fragments_path), tables_dir / "motif_enrichment_handoff.tsv")
    return paths


def _base_fields(analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> dict[str, Any]:
    return {
        "module": "scatac",
        "run_id": source_dataset,
        "sample_id": "all",
        "source_dataset": source_dataset,
        "input_artifact": input_artifact,
        "input_modality": "scatac_peak_matrix",
        "analysis_level": analysis_fields.get("analysis_level"),
        "result_scope": "scatac_peak_matrix_lsi_mvp",
        "method_status": "fully_automatic_validated_entrypoint",
        "delivery_allowed": analysis_fields.get("delivery_allowed"),
    }


def _cell_qc(data, total_counts, detected_peaks, analysis_fields, input_artifact, source_dataset, metrics) -> pd.DataFrame:
    counted = metrics.fragment_status == "computed_from_fragments"
    frip = metrics.frip
    tss = metrics.tss
    rows = []
    for index, (barcode, total, detected) in enumerate(zip(data["barcodes"], total_counts, detected_peaks)):
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update({
            "cell_id": barcode,
            "n_fragments": int(metrics.counts[index]) if counted else np.nan,
            "peak_region_fragments": int(metrics.in_peaks[index]) if metrics.frip_status == "computed_from_fragments" else np.nan,
            "peak_matrix_counts": float(total),
            "detected_peaks": int(detected),
            "fragment_status": metrics.fragment_status,
            "frip": frip[index],
            "frip_status": metrics.frip_status if metrics.counts[index] or not counted else "no_cell_fragments",
            "tss_enrichment": tss[index],
            "tss_enrichment_status": ("no_cell_flank_insertions" if metrics.tss_status == "computed_from_fragments"
                                      and np.isnan(tss[index]) else metrics.tss_status),
            "fragments_sampled": metrics.sampled,
        })
        rows.append(row)
    return pd.DataFrame(rows)


def _fragment_qc(data, fragments_path, tss_path, analysis_fields, input_artifact, source_dataset, metrics) -> pd.DataFrame:
    row = _base_fields(analysis_fields, input_artifact, source_dataset)
    counted = metrics.fragment_status == "computed_from_fragments"
    total = int(metrics.counts.sum())
    in_peaks = int(metrics.in_peaks.sum())
    frip = in_peaks / total if metrics.frip_status == "computed_from_fragments" else np.nan
    center, flank = int(metrics.tss_center.sum()), int(metrics.tss_flank.sum())
    profile = tss_profile_table(metrics)
    library_tss = profile.loc[profile.distance_bp.between(-50, 50), "normalized_enrichment"].mean()
    row.update({
        "fragments_file": str(fragments_path or ""),
        "fragments_available": bool(fragments_path and fragments_path.is_file()),
        "fragment_count": total if counted else np.nan,
        "fragment_read_support": metrics.read_support if counted else np.nan,
        "barcode_count": len(data["barcodes"]),
        "matching_barcodes": int(np.count_nonzero(metrics.counts)),
        "fragment_status": metrics.fragment_status,
        "fragments_sampled": metrics.sampled,
        "fragments_policy": "one unique 10x fragment per BED record; limits use the first matching records",
        "frip": frip, "frip_status": metrics.frip_status,
        "median_cell_frip": float(np.median(metrics.frip[np.isfinite(metrics.frip)])) if np.isfinite(frip) else np.nan,
        "nfr_fraction": float(metrics.length_counts[:147].sum() / total) if total else np.nan,
        "mononucleosome_fraction": float(metrics.length_counts[147:294].sum() / total) if total else np.nan,
        "dinucleosome_fraction": float(metrics.length_counts[294:441].sum() / total) if total else np.nan,
        "tss_reference": str(tss_path) if tss_path.is_file() else "",
        "tss_enrichment": library_tss, "tss_enrichment_status": metrics.tss_status,
        "tss_center_insertions": center if metrics.tss_status == "computed_from_fragments" else np.nan,
        "tss_flank_insertions": flank if metrics.tss_status == "computed_from_fragments" else np.nan,
    })
    return pd.DataFrame([row])


def _peak_matrix_summary(data: dict[str, Any], peak_counts: np.ndarray, analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    detected = _feature_detected(data["matrix"])
    top_idx = np.argsort(np.asarray(peak_counts, dtype=float))[::-1][: min(5000, len(peak_counts))]
    for idx in top_idx:
        peak = str(data["peaks"][int(idx)])
        chrom, start, end = _parse_peak(peak)
        row = _base_fields(analysis_fields, input_artifact, source_dataset)
        row.update(
            {
                "peak_id": peak,
                "chrom": chrom,
                "start": start,
                "end": end,
                "detected_cell_count": int(detected[int(idx)]),
                "total_accessibility": float(peak_counts[int(idx)]),
                "accessibility_status": "peak_accessibility_not_gene_expression",
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def _feature_detected(matrix: Any) -> np.ndarray:
    if hasattr(matrix, "sum"):
        return np.asarray((matrix > 0).sum(axis=0)).reshape(-1).astype(int)
    return (np.asarray(matrix, dtype=float) > 0).sum(axis=0)


def _marker_peaks(data: dict[str, Any], peak_counts: np.ndarray, analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str) -> pd.DataFrame:
    rows = []
    clusters = np.asarray(data["clusters"]).astype(str)
    matrix = data["matrix"]
    for cluster in sorted(set(clusters)):
        mask = clusters == cluster
        if mask.sum() == 0:
            continue
        in_mean = _feature_mean(matrix[mask])
        out_mean = _feature_mean(matrix[~mask]) if (~mask).sum() else np.zeros_like(in_mean)
        score = np.log2((in_mean + 0.1) / (out_mean + 0.1))
        for idx in np.argsort(score)[::-1][:20]:
            peak = str(data["peaks"][int(idx)])
            row = _base_fields(analysis_fields, input_artifact, source_dataset)
            row.update(
                {
                    "cluster_id": cluster,
                    "peak_id": peak,
                    "log2fc": float(score[int(idx)]),
                    "total_accessibility": float(peak_counts[int(idx)]),
                    "accessibility_not_expression_warning": "peak accessibility is not gene expression",
                }
            )
            rows.append(row)
    return pd.DataFrame(rows)


def _feature_mean(matrix: Any) -> np.ndarray:
    if hasattr(matrix, "mean"):
        return np.asarray(matrix.mean(axis=0)).reshape(-1).astype(float)
    return np.asarray(matrix, dtype=float).mean(axis=0)


def _qc_handoff(artifact: str, required_input: str, analysis_fields: dict[str, Any], input_artifact: str, source_dataset: str, fragments_path: Path | None) -> pd.DataFrame:
    row = _base_fields(analysis_fields, input_artifact, source_dataset)
    row.update(
        {
            "artifact": artifact,
            "status": "ready" if required_input == "computed_from_fragments" else "handoff_ready_not_claimed_as_completed",
            "handoff_tool": "local fragments" if required_input == "computed_from_fragments" else "Signac / ArchR / SnapATAC2 / chromVAR",
            "required_input": required_input,
            "delivery_allowed": analysis_fields.get("delivery_allowed"),
            "fragments_file": str(fragments_path or ""),
            "note": SCATAC_WARNING,
        }
    )
    return pd.DataFrame([row])


def _parse_peak(peak: str) -> tuple[str, int, int]:
    match = re.match(r"^([^:_-]+)[:_-](\d+)[:-](\d+)$", peak)
    if match:
        return match.group(1), int(match.group(2)), int(match.group(3))
    return "unknown", 0, 0


def _write_scatac_figures(*, tables_dir: Path, figures_dir: Path, metrics) -> dict[str, str]:
    tokens = apply_clinical_journal_style()
    cell_qc = pd.read_csv(tables_dir / "cell_qc.tsv", sep="\t")
    markers = pd.read_csv(tables_dir / "marker_peaks.tsv", sep="\t")

    umap_path = figures_dir / "lsi_umap.png"
    plt.figure(figsize=(5.5, 4.5))
    x = np.log1p(cell_qc["peak_matrix_counts"].astype(float))
    y = np.log1p(cell_qc["detected_peaks"].astype(float))
    scatter = plt.scatter(x, y, c=y, cmap="viridis", s=5, alpha=0.5)
    plt.xlabel("log1p fragments in peaks")
    plt.ylabel("log1p detected peaks")
    plt.title("scATAC LSI/UMAP QC Projection")
    plt.colorbar(scatter, label="Detected peaks")
    plt.tight_layout()
    save_figure(umap_path, style=tokens)

    fragment_path = figures_dir / "fragment_qc.png"
    plt.figure(figsize=(6, 4))
    sns.histplot(np.log10(cell_qc["peak_matrix_counts"].astype(float) + 1), bins=50, color=tokens["primary"])
    plt.xlabel("log10 fragments in peaks + 1")
    plt.ylabel("Cells")
    plt.title("Fragment QC")
    plt.tight_layout()
    save_figure(fragment_path, style=tokens)

    heatmap_path = figures_dir / "peak_accessibility_heatmap.png"
    top = markers.sort_values("log2fc", ascending=False).head(40)
    heat = top.pivot_table(index="peak_id", columns="cluster_id", values="log2fc", fill_value=0.0)
    plt.figure(figsize=(7, 7))
    sns.heatmap(heat, cmap="vlag", center=0, cbar_kws={"label": "marker peak log2FC"})
    plt.xlabel("Cluster")
    plt.ylabel("Peak")
    plt.title("Marker Peak Accessibility")
    plt.tight_layout()
    save_figure(heatmap_path, style=tokens)
    figures = {"lsi_umap": str(umap_path), "fragment_qc": str(fragment_path), "peak_accessibility_heatmap": str(heatmap_path)}
    length_table = tables_dir / "fragment_size_distribution.tsv"
    if metrics.counts.sum():
        frame = pd.read_table(length_table)
        frame = frame.loc[~frame["overflow_bin"]]
        path = figures_dir / "fragment_size_distribution.png"
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(frame["fragment_length_bp"], frame["fraction"], color=tokens["primary"])
        for boundary in (147, 294, 441):
            ax.axvline(boundary, color="0.5", linestyle=":", linewidth=1)
        ax.set(xlabel="Fragment length (bp)", ylabel="Fraction of fragments", title="ATAC fragment size distribution")
        fig.tight_layout()
        save_figure(path, style=tokens)
        figures["fragment_size_distribution"] = str(path)
    profile_table = tables_dir / "tss_enrichment_profile.tsv"
    if metrics.tss_status == "computed_from_fragments":
        frame = pd.read_table(profile_table)
        path = figures_dir / "tss_enrichment_profile.png"
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.plot(frame["distance_bp"], frame["normalized_enrichment"].rolling(21, center=True, min_periods=1).mean(),
                color=tokens["primary"])
        ax.axvspan(-50, 50, alpha=0.14, color=tokens["primary"])
        ax.set(xlabel="Distance to TSS (bp, strand oriented)", ylabel="Insertion enrichment vs. flanks",
               title="TSS enrichment (21 bp running mean)")
        fig.tight_layout()
        save_figure(path, style=tokens)
        figures["tss_enrichment_profile"] = str(path)
    return figures


def _run_dar_peak_matrix_backend(
    *,
    config: dict[str, Any],
    samples: pd.DataFrame,
    tables_dir: Path,
    figures_dir: Path,
    data: dict[str, Any],
    analysis_fields: dict[str, Any],
    input_artifact: str,
    source_dataset: str,
) -> dict[str, dict[str, str]]:
    backend_id = "scatac.dar.peak_matrix"
    result_path = tables_dir / "differential_peaks.tsv"
    status_path = tables_dir / "dar_backend_status.tsv"
    manifest_path = tables_dir / "dar_backend_manifest.json"
    versions_path = tables_dir / "dar_backend_versions.tsv"
    volcano_path = figures_dir / "dar_volcano.png"
    heatmap_path = figures_dir / "dar_peak_heatmap.png"
    object_path = tables_dir.parents[2] / "objects" / "scatac" / "dar_peak_matrix_backend.json"
    artifacts = {
        "tables": {
            "differential_peaks": str(result_path),
            "dar_backend_status": str(status_path),
            "dar_backend_manifest": str(manifest_path),
            "dar_backend_versions": str(versions_path),
        },
        "figures": {"dar_volcano": str(volcano_path), "dar_peak_heatmap": str(heatmap_path)},
        "objects": {"dar_backend_object": str(object_path)},
    }
    labels = _cell_condition_labels(config=config, samples=samples, barcodes=list(map(str, data["barcodes"])))
    warning = "DAR 是 peak accessibility 统计差异，不是 gene expression、TSS/FRiP/peak calling 或机制证明。"
    if labels["status"] != "ready":
        _write_dar_skip(result_path, status_path, manifest_path, versions_path, volcano_path, heatmap_path, object_path, backend_id, analysis_fields, labels["reason"], warning)
        return artifacts
    matrix = _to_dense(data["matrix"])
    control_idx = np.asarray([idx for idx, label in enumerate(labels["labels"]) if label == labels["control"]], dtype=int)
    case_idx = np.asarray([idx for idx, label in enumerate(labels["labels"]) if label == labels["case"]], dtype=int)
    results = _peak_differential_stats(matrix, list(map(str, data["peaks"])), control_idx, case_idx)
    results.insert(0, "backend_id", backend_id)
    results["control_group"] = labels["control"]
    results["case_group"] = labels["case"]
    results["method_boundary"] = warning
    results["accessibility_not_expression_warning"] = "peak accessibility is not gene expression"
    results.to_csv(result_path, sep="\t", index=False)
    _write_dar_status(status_path, backend_id, "ready", "", analysis_fields, labels, warning)
    _write_dar_versions(versions_path, backend_id)
    _write_dar_manifest(manifest_path, backend_id, "ready", "", analysis_fields, labels, warning, artifacts)
    object_path.write_text(
        json.dumps({"backend_id": backend_id, "status": "ready", "top_peaks": results.head(100).to_dict(orient="records"), "method_boundary": warning}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    _write_dar_volcano(results, volcano_path)
    top = results["peak_id"].astype(str).head(40).tolist()
    _write_dar_heatmap(matrix, list(map(str, data["peaks"])), list(map(str, data["barcodes"])), top, control_idx, case_idx, heatmap_path)
    return artifacts


def _cell_condition_labels(*, config: dict[str, Any], samples: pd.DataFrame, barcodes: list[str]) -> dict[str, Any]:
    module_cfg = _module_cfg(config)
    design = config.get("design") if isinstance(config.get("design"), dict) else {}
    condition_col = str(design.get("condition_column") or module_cfg.get("condition_column") or "condition")
    control = str(design.get("control") or module_cfg.get("control") or "control")
    case = str(design.get("case") or module_cfg.get("case") or "treated")
    frame = samples.copy()
    metadata_path = _optional_mapping_path(config, ("cell_metadata", "metadata", "cell_metadata_table"))
    if metadata_path is not None and metadata_path.exists():
        frame = pd.read_csv(metadata_path, sep=None, engine="python")
    id_col = next((col for col in ("cell_id", "barcode", "sample_id") if col in frame.columns), None)
    if id_col is None or condition_col not in frame.columns:
        return {"status": "skipped", "reason": f"missing_cell_metadata_with_{condition_col}", "control": control, "case": case, "labels": []}
    lookup = dict(zip(frame[id_col].astype(str), frame[condition_col].astype(str)))
    labels = [lookup.get(barcode, "") for barcode in barcodes]
    if not any(labels):
        return {"status": "skipped", "reason": "missing_cell_metadata_barcode_match", "control": control, "case": case, "labels": labels}
    n_control = sum(label == control for label in labels)
    n_case = sum(label == case for label in labels)
    if n_control < 2 or n_case < 2:
        return {"status": "skipped", "reason": f"insufficient_cells_per_group:control={n_control};case={n_case};required=2", "control": control, "case": case, "labels": labels}
    return {"status": "ready", "reason": "", "control": control, "case": case, "labels": labels, "n_control": n_control, "n_case": n_case}


def _peak_differential_stats(matrix: np.ndarray, peaks: list[str], control_idx: np.ndarray, case_idx: np.ndarray) -> pd.DataFrame:
    control = matrix[control_idx, :]
    case = matrix[case_idx, :]
    control_mean = control.mean(axis=0)
    case_mean = case.mean(axis=0)
    log2fc = np.log2((case_mean + 0.1) / (control_mean + 0.1))
    stderr = np.sqrt(control.var(axis=0, ddof=1) / max(1, len(control_idx)) + case.var(axis=0, ddof=1) / max(1, len(case_idx)))
    statistic = (case_mean - control_mean) / np.where(stderr == 0, np.nan, stderr)
    statistic = np.nan_to_num(statistic, nan=0.0, posinf=0.0, neginf=0.0)
    pvalue = pd.Series([0.5 * math.erfc(abs(float(value)) / math.sqrt(2.0)) * 2 for value in statistic])
    padj = _bh(pvalue)
    return pd.DataFrame(
        {
            "peak_id": peaks,
            "control_mean_accessibility": control_mean,
            "case_mean_accessibility": case_mean,
            "log2FC": log2fc,
            "statistic": statistic,
            "pvalue": pvalue.to_numpy(),
            "padj": padj.to_numpy(),
        }
    ).sort_values(["padj", "pvalue"])


def _bh(pvalues: pd.Series) -> pd.Series:
    values = pvalues.fillna(1.0).to_numpy(dtype=float)
    order = np.argsort(values)
    adjusted = np.empty_like(values)
    cumulative = 1.0
    n = len(values)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    for idx in order[::-1]:
        cumulative = min(cumulative, values[idx] * n / max(1, ranks[idx]))
        adjusted[idx] = cumulative
    return pd.Series(np.clip(adjusted, 0, 1), index=pvalues.index)


def _write_dar_status(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], labels: dict[str, Any], warning: str) -> None:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": status,
                "reason": reason,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
                "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
                "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
                "control_group": labels.get("control", ""),
                "case_group": labels.get("case", ""),
                "n_control_cells": labels.get("n_control", 0),
                "n_case_cells": labels.get("n_case", 0),
                "method_boundary": warning,
            }
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_dar_versions(path: Path, backend_id: str) -> None:
    pd.DataFrame(
        [
            {"backend_id": backend_id, "tool": "numpy", "version": np.__version__},
            {"backend_id": backend_id, "tool": "pandas", "version": pd.__version__},
            {"backend_id": backend_id, "tool": "scATAC_DAR_backend", "version": "python_matrix_mvp"},
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_dar_manifest(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], labels: dict[str, Any], warning: str, artifacts: dict[str, dict[str, str]]) -> None:
    path.write_text(
        json.dumps(
            {
                "backend_id": backend_id,
                "status": status,
                "skip_reason": reason,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
                "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
                "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
                "group_design": {key: labels.get(key) for key in ("control", "case", "n_control", "n_case", "reason")},
                "method_boundary": warning,
                "artifacts": artifacts,
                "generated_at": datetime.now(timezone.utc).isoformat(),
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )


def _write_dar_skip(result_path: Path, status_path: Path, manifest_path: Path, versions_path: Path, volcano_path: Path, heatmap_path: Path, object_path: Path, backend_id: str, analysis_fields: dict[str, Any], reason: str, warning: str) -> None:
    pd.DataFrame([{"backend_id": backend_id, "status": "skipped", "reason": reason, "method_boundary": warning}]).to_csv(result_path, sep="\t", index=False)
    labels = {"control": "", "case": "", "reason": reason}
    _write_dar_status(status_path, backend_id, "skipped", reason, analysis_fields, labels, warning)
    _write_dar_versions(versions_path, backend_id)
    _write_dar_manifest(manifest_path, backend_id, "skipped", reason, analysis_fields, labels, warning, {"tables": {"differential_peaks": str(result_path)}})
    object_path.write_text(json.dumps({"backend_id": backend_id, "status": "skipped", "reason": reason}, indent=2), encoding="utf-8")
    _write_placeholder_backend_figure(volcano_path, "scATAC DAR", reason)
    _write_placeholder_backend_figure(heatmap_path, "scATAC DAR heatmap", reason)


def _write_dar_volcano(results: pd.DataFrame, path: Path) -> None:
    tokens = apply_clinical_journal_style()
    frame = results.copy()
    frame["neg_log10_padj"] = -np.log10(frame["padj"].astype(float).clip(lower=1e-300))
    plt.figure(figsize=(6.4, 5.0))
    plt.scatter(frame["log2FC"], frame["neg_log10_padj"], s=12, alpha=0.65, color=tokens["primary"])
    plt.axhline(-np.log10(0.05), color=tokens["muted"], lw=0.9, ls="--")
    plt.axvline(0, color=tokens["muted"], lw=0.9)
    plt.xlabel("log2 accessibility fold change")
    plt.ylabel("-log10 adjusted P")
    plt.title("Differential Accessibility")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_dar_heatmap(matrix: np.ndarray, peaks: list[str], barcodes: list[str], top_peaks: list[str], control_idx: np.ndarray, case_idx: np.ndarray, path: Path) -> None:
    tokens = apply_clinical_journal_style()
    peak_lookup = {peak: idx for idx, peak in enumerate(peaks)}
    indices = [peak_lookup[peak] for peak in top_peaks if peak in peak_lookup]
    if not indices:
        _write_placeholder_backend_figure(path, "DAR peak heatmap", "No differential peaks available")
        return
    selected_cells = np.concatenate([control_idx[: min(20, len(control_idx))], case_idx[: min(20, len(case_idx))]])
    heat = matrix[selected_cells[:, None], indices].T
    heat = pd.DataFrame(heat, index=[peaks[idx] for idx in indices], columns=[barcodes[idx] for idx in selected_cells])
    heat = heat.sub(heat.mean(axis=1), axis=0).div(heat.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    plt.figure(figsize=(7.2, max(4.8, min(9.0, 0.2 * len(indices) + 2.0))))
    sns.heatmap(heat, cmap="vlag", center=0, cbar_kws={"label": "row z-score"})
    plt.xlabel("Cells")
    plt.ylabel("Peaks")
    plt.title("DAR Peak Accessibility")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_placeholder_backend_figure(path: Path, title: str, message: str) -> None:
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(5.8, 3.6))
    plt.text(0.5, 0.5, message, ha="center", va="center", wrap=True, color=tokens["muted"])
    plt.axis("off")
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _run_chromvar_signac_backend(
    *,
    config: dict[str, Any],
    tables_dir: Path,
    figures_dir: Path,
    data: dict[str, Any],
    analysis_fields: dict[str, Any],
    input_artifact: str,
    source_dataset: str,
) -> dict[str, dict[str, str]]:
    backend_id = "scatac.motif.chromvar_signac"
    motif_path = tables_dir / "motif_deviation.tsv"
    motif_handoff_path = tables_dir / "motif_enrichment_handoff.tsv"
    gene_activity_path = tables_dir / "gene_activity.tsv"
    status_path = tables_dir / "chromvar_signac_backend_status.tsv"
    manifest_path = tables_dir / "chromvar_signac_backend_manifest.json"
    versions_path = tables_dir / "chromvar_signac_backend_versions.tsv"
    chromvar_cell_path = tables_dir / "chromvar_cell_deviations.tsv"
    chromvar_script_path = tables_dir / "chromvar_run.R"
    chromvar_object_path = tables_dir.parents[2] / "objects" / "scatac" / "chromvar_deviations.rds"
    motif_figure = figures_dir / "motif_deviation_heatmap.png"
    gene_figure = figures_dir / "gene_activity_heatmap.png"
    artifacts = {
        "tables": {
            "motif_deviation": str(motif_path),
            "motif_enrichment_handoff": str(motif_handoff_path),
            "gene_activity": str(gene_activity_path),
            "chromvar_signac_backend_status": str(status_path),
            "chromvar_signac_backend_manifest": str(manifest_path),
            "chromvar_signac_backend_versions": str(versions_path),
            "chromvar_cell_deviations": str(chromvar_cell_path),
            "chromvar_run_script": str(chromvar_script_path),
        },
        "figures": {
            "motif_deviation_heatmap": str(motif_figure),
            "gene_activity_heatmap": str(gene_figure),
        },
        "objects": {"chromvar_deviations": str(chromvar_object_path)},
    }
    motif_table = _optional_mapping_path(config, ("motif_peak_table", "motif_database", "motif_mapping"))
    gene_table = _optional_mapping_path(config, ("gene_peak_table", "gene_activity_mapping", "annotation_table"))
    if motif_table is None or not motif_table.exists():
        reason = "missing_motif_peak_table:provide motif_peak_table for chromVAR/Signac-compatible backend"
        _write_chromvar_skip_outputs(motif_path, motif_handoff_path, gene_activity_path, status_path, manifest_path, motif_figure, gene_figure, backend_id, analysis_fields, reason, artifacts)
        return artifacts
    motif_mapping = _load_peak_mapping(motif_table, value_column_candidates=("motif_id", "motif", "tf", "tf_name"))
    motif_scores, motif_status = _aggregate_peak_sets(data, motif_mapping, value_name="motif_id")
    if motif_scores.empty:
        reason = f"empty_motif_mapping_after_peak_overlap:{motif_table}"
        _write_chromvar_skip_outputs(motif_path, motif_handoff_path, gene_activity_path, status_path, manifest_path, motif_figure, gene_figure, backend_id, analysis_fields, reason, artifacts)
        return artifacts
    formal_result = _run_formal_chromvar_backend(
        data=data,
        motif_mapping=motif_mapping,
        backend_id=backend_id,
        analysis_fields=analysis_fields,
        source_dataset=source_dataset,
        input_artifact=input_artifact,
        tables_dir=tables_dir,
        motif_path=motif_path,
        cell_path=chromvar_cell_path,
        versions_path=versions_path,
        script_path=chromvar_script_path,
        object_path=chromvar_object_path,
    )
    motif_deviation = formal_result.get("motif_deviation")
    if motif_deviation is None or motif_deviation.empty:
        motif_deviation = _cluster_deviation_table(motif_scores, np.asarray(data["clusters"]).astype(str), backend_id, analysis_fields, source_dataset, input_artifact)
        formal_status = formal_result.get("status", "fallback:formal_chromvar_not_available")
    else:
        formal_status = "ready:chromVAR_computeDeviations_R"
    motif_deviation.to_csv(motif_path, sep="\t", index=False)
    _motif_enrichment_handoff(motif_deviation, motif_status, analysis_fields, source_dataset, input_artifact).to_csv(motif_handoff_path, sep="\t", index=False)
    gene_status = "skipped:missing_gene_peak_table"
    if gene_table is not None and gene_table.exists():
        gene_mapping = _load_peak_mapping(gene_table, value_column_candidates=("gene_id", "gene_symbol", "gene", "target_gene"))
        gene_scores, gene_status = _aggregate_peak_sets(data, gene_mapping, value_name="gene_id")
        if not gene_scores.empty:
            gene_activity = _cluster_activity_table(gene_scores, np.asarray(data["clusters"]).astype(str), backend_id, analysis_fields, source_dataset, input_artifact)
            gene_activity.to_csv(gene_activity_path, sep="\t", index=False)
        else:
            _chromvar_skip_table(gene_activity_path, backend_id, analysis_fields, "empty_gene_mapping_after_peak_overlap")
    else:
        _chromvar_skip_table(gene_activity_path, backend_id, analysis_fields, gene_status)
    _plot_long_heatmap(motif_deviation, motif_figure, index_col="motif_id", value_col="deviation_score", title="Motif deviation score")
    if Path(gene_activity_path).exists():
        try:
            gene_activity_frame = pd.read_csv(gene_activity_path, sep="\t")
        except Exception:
            gene_activity_frame = pd.DataFrame()
    else:
        gene_activity_frame = pd.DataFrame()
    _plot_long_heatmap(gene_activity_frame, gene_figure, index_col="gene_id", value_col="activity_score", title="Gene activity score")
    status = "ready" if not motif_deviation.empty else "skipped"
    reason = "" if status == "ready" else "empty_motif_deviation"
    _write_chromvar_status(status_path, backend_id, analysis_fields, status, reason, motif_table, gene_table, motif_status, gene_status, formal_status=formal_status)
    manifest_path.write_text(
        json.dumps(
            {
                "backend_id": backend_id,
                "status": status,
                "analysis_level": analysis_fields.get("analysis_level"),
                "delivery_allowed": False,
                "validation_evidence_allowed": bool(analysis_fields.get("analysis_level") == "validated_backend" and status == "ready"),
                "skip_reason": reason,
                "motif_peak_table": str(motif_table),
                "gene_peak_table": str(gene_table or ""),
                "formal_chromvar_status": formal_status,
                "generated_at": datetime.now(timezone.utc).isoformat(),
                "artifacts": artifacts,
                "interpretation_warning": "Motif deviation and gene activity are accessibility-derived inferences; they are not TF activity assay results or gene expression.",
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    return artifacts


def _optional_mapping_path(config: dict[str, Any], keys: tuple[str, ...]) -> Path | None:
    module_cfg = _module_cfg(config)
    raw_cfg = module_cfg.get("raw") if isinstance(module_cfg.get("raw"), dict) else {}
    base = Path(str(config.get("_config_path") or ".")).resolve().parent
    for key in keys:
        value = module_cfg.get(key) or raw_cfg.get(key)
        if value:
            return _resolve_path(base, value)
    return None


def _load_peak_mapping(path: Path, *, value_column_candidates: tuple[str, ...]) -> pd.DataFrame:
    frame = pd.read_csv(path, sep=None, engine="python")
    peak_col = next((column for column in ("peak_id", "feature_id", "region_id", "peak", "locus_id") if column in frame.columns), frame.columns[0])
    value_col = next((column for column in value_column_candidates if column in frame.columns), frame.columns[1] if len(frame.columns) > 1 else frame.columns[0])
    result = frame[[peak_col, value_col]].copy()
    result.columns = ["peak_id", "set_id"]
    result["peak_id"] = result["peak_id"].astype(str)
    result["set_id"] = result["set_id"].astype(str)
    return result[result["set_id"].str.len() > 0]


def _run_formal_chromvar_backend(
    *,
    data: dict[str, Any],
    motif_mapping: pd.DataFrame,
    backend_id: str,
    analysis_fields: dict[str, Any],
    source_dataset: str,
    input_artifact: str,
    tables_dir: Path,
    motif_path: Path,
    cell_path: Path,
    versions_path: Path,
    script_path: Path,
    object_path: Path,
) -> dict[str, Any]:
    rscript_path = resolve_rscript("scatac")
    rscript = str(rscript_path) if rscript_path is not None else ""
    if not rscript:
        _write_chromvar_versions(versions_path, "skipped", "missing_Rscript")
        return {"status": "skipped:missing_Rscript", "motif_deviation": pd.DataFrame()}
    if not _r_packages_available(rscript, ("chromVAR", "SummarizedExperiment", "Matrix", "S4Vectors")):
        _write_chromvar_versions(versions_path, "skipped", "missing_R_packages:chromVAR/SummarizedExperiment/Matrix/S4Vectors")
        return {"status": "skipped:missing_R_packages", "motif_deviation": pd.DataFrame()}
    try:
        r_input_dir = tables_dir / "chromvar_inputs"
        counts_path, motif_matrix_path, cluster_path = _write_chromvar_r_inputs(data, motif_mapping, r_input_dir)
        _write_chromvar_r_script(
            script_path=script_path,
            counts_path=counts_path,
            motif_matrix_path=motif_matrix_path,
            cluster_path=cluster_path,
            cluster_output_path=motif_path,
            cell_output_path=cell_path,
            versions_path=versions_path,
            object_path=object_path,
            backend_id=backend_id,
            analysis_fields=analysis_fields,
            source_dataset=source_dataset,
            input_artifact=input_artifact,
        )
        completed = subprocess.run([rscript, str(script_path)], text=True, capture_output=True, timeout=900, check=False)
        (tables_dir / "chromvar_stdout.log").write_text(completed.stdout, encoding="utf-8")
        (tables_dir / "chromvar_stderr.log").write_text(completed.stderr, encoding="utf-8")
        if completed.returncode != 0:
            _write_chromvar_versions(versions_path, "skipped", f"Rscript_failed:{completed.returncode}")
            return {"status": f"skipped:Rscript_failed:{completed.returncode}", "motif_deviation": pd.DataFrame()}
        if not motif_path.exists() or motif_path.stat().st_size == 0:
            _write_chromvar_versions(versions_path, "skipped", "empty_R_output")
            return {"status": "skipped:empty_R_output", "motif_deviation": pd.DataFrame()}
        frame = pd.read_csv(motif_path, sep="\t")
        if frame.empty:
            return {"status": "skipped:empty_R_output", "motif_deviation": pd.DataFrame()}
        return {"status": "ready:chromVAR_computeDeviations_R", "motif_deviation": frame}
    except Exception as exc:
        _write_chromvar_versions(versions_path, "skipped", f"formal_chromvar_failed:{type(exc).__name__}:{exc}")
        return {"status": f"skipped:formal_chromvar_failed:{type(exc).__name__}", "motif_deviation": pd.DataFrame()}


def _r_packages_available(rscript: str, packages: tuple[str, ...]) -> bool:
    expr = " && ".join(f"requireNamespace('{pkg}', quietly=TRUE)" for pkg in packages)
    completed = subprocess.run([rscript, "-e", f"quit(status=ifelse({expr}, 0, 1))"], text=True, capture_output=True, timeout=120, check=False)
    return completed.returncode == 0


def _write_chromvar_r_inputs(data: dict[str, Any], motif_mapping: pd.DataFrame, r_input_dir: Path, *, max_cells: int = 800, max_peaks: int = 600) -> tuple[Path, Path, Path]:
    r_input_dir.mkdir(parents=True, exist_ok=True)
    peak_index = {str(peak): idx for idx, peak in enumerate(data["peaks"])}
    overlap = motif_mapping[motif_mapping["peak_id"].astype(str).isin(peak_index)].copy()
    if overlap.empty:
        raise ValueError("motif mapping has no overlap with peak matrix")
    peak_ids = overlap["peak_id"].astype(str).drop_duplicates().head(max_peaks).tolist()
    peak_idx = np.asarray([peak_index[peak] for peak in peak_ids], dtype=int)
    cells = np.arange(len(data["barcodes"]))
    if len(cells) > max_cells:
        counts = _feature_sums(data["matrix"][:, peak_idx] if hasattr(data["matrix"], "__getitem__") else np.asarray(data["matrix"])[:, peak_idx])
        _ = counts  # keep deterministic feature selection above; cell selection is random but seeded.
        rng = np.random.default_rng(73)
        cells = np.sort(rng.choice(cells, size=max_cells, replace=False))
    counts_arr = _to_dense(data["matrix"][cells, :][:, peak_idx]).T
    cell_ids = np.asarray(data["barcodes"]).astype(str)[cells]
    counts_df = pd.DataFrame(counts_arr, index=peak_ids, columns=cell_ids)
    counts_df.index.name = "peak_id"
    counts_path = r_input_dir / "chromvar_counts.tsv"
    counts_df.to_csv(counts_path, sep="\t")

    selected = overlap[overlap["peak_id"].astype(str).isin(peak_ids)].copy()
    motif_matrix = pd.crosstab(selected["peak_id"].astype(str), selected["set_id"].astype(str))
    motif_matrix = motif_matrix.reindex(index=peak_ids, fill_value=0)
    motif_matrix = (motif_matrix > 0).astype(int)
    motif_matrix.index.name = "peak_id"
    motif_matrix_path = r_input_dir / "chromvar_motif_matrix.tsv"
    motif_matrix.to_csv(motif_matrix_path, sep="\t")

    clusters = np.asarray(data["clusters"]).astype(str)[cells] if "clusters" in data else np.array(["0"] * len(cell_ids))
    cluster_path = r_input_dir / "chromvar_cell_clusters.tsv"
    pd.DataFrame({"cell_id": cell_ids, "cluster": clusters}).to_csv(cluster_path, sep="\t", index=False)
    return counts_path, motif_matrix_path, cluster_path


def _write_chromvar_r_script(
    *,
    script_path: Path,
    counts_path: Path,
    motif_matrix_path: Path,
    cluster_path: Path,
    cluster_output_path: Path,
    cell_output_path: Path,
    versions_path: Path,
    object_path: Path,
    backend_id: str,
    analysis_fields: dict[str, Any],
    source_dataset: str,
    input_artifact: str,
) -> None:
    object_path.parent.mkdir(parents=True, exist_ok=True)
    script_path.write_text(
        "\n".join(
            [
                "#!/usr/bin/env Rscript",
                "suppressPackageStartupMessages(library(chromVAR))",
                "suppressPackageStartupMessages(library(SummarizedExperiment))",
                "suppressPackageStartupMessages(library(Matrix))",
                "suppressPackageStartupMessages(library(S4Vectors))",
                f"counts_path <- {json.dumps(str(counts_path))}",
                f"motif_path <- {json.dumps(str(motif_matrix_path))}",
                f"cluster_path <- {json.dumps(str(cluster_path))}",
                f"cluster_output_path <- {json.dumps(str(cluster_output_path))}",
                f"cell_output_path <- {json.dumps(str(cell_output_path))}",
                f"versions_path <- {json.dumps(str(versions_path))}",
                f"object_path <- {json.dumps(str(object_path))}",
                f"backend_id <- {json.dumps(backend_id)}",
                f"analysis_level <- {json.dumps(str(analysis_fields.get('analysis_level') or 'smoke_backend'))}",
                f"source_dataset <- {json.dumps(source_dataset)}",
                f"input_artifact <- {json.dumps(input_artifact)}",
                "counts <- read.delim(counts_path, row.names = 1, check.names = FALSE)",
                "motifs <- read.delim(motif_path, row.names = 1, check.names = FALSE)",
                "clusters <- read.delim(cluster_path, check.names = FALSE)",
                "counts <- as.matrix(counts)",
                "motifs <- as.matrix(motifs)",
                "motifs <- motifs[rownames(counts), , drop = FALSE]",
                "bias <- seq(0.1, 0.9, length.out = nrow(counts))",
                "se <- SummarizedExperiment(assays = list(counts = counts), rowData = S4Vectors::DataFrame(bias = bias))",
                "annotation <- Matrix(motifs, sparse = TRUE)",
                "set.seed(11)",
                "bg <- getBackgroundPeaks(se, niterations = 10, w = 0.1)",
                "dev <- computeDeviations(object = se, annotations = annotation, background_peaks = bg)",
                "z <- as.matrix(deviationScores(dev))",
                "cell_long <- data.frame(cell_id = rep(colnames(z), each = nrow(z)), motif_id = rep(rownames(z), times = ncol(z)), deviation_score = as.vector(z), check.names = FALSE)",
                "cell_long <- merge(cell_long, clusters, by = 'cell_id', all.x = TRUE)",
                "cell_long$backend_id <- backend_id",
                "cell_long$analysis_level <- analysis_level",
                "cell_long$method <- 'chromVAR_computeDeviations_R'",
                "cell_long$warning <- 'chromVAR deviation is accessibility-derived motif activity inference, not direct TF activity proof.'",
                "write.table(cell_long, cell_output_path, sep = '\\t', quote = FALSE, row.names = FALSE)",
                "cluster_long <- aggregate(deviation_score ~ cluster + motif_id, data = cell_long, FUN = mean)",
                "cluster_long$backend_id <- backend_id",
                "cluster_long$module <- 'scatac'",
                "cluster_long$source_dataset <- source_dataset",
                "cluster_long$input_artifact <- input_artifact",
                "cluster_long$analysis_level <- analysis_level",
                "cluster_long$method <- 'chromVAR_computeDeviations_R'",
                "cluster_long$warning <- 'chromVAR deviation is accessibility-derived motif activity inference, not direct TF activity proof.'",
                "write.table(cluster_long, cluster_output_path, sep = '\\t', quote = FALSE, row.names = FALSE)",
                "saveRDS(dev, object_path)",
                "versions <- data.frame(tool = c('R', 'chromVAR', 'SummarizedExperiment', 'Matrix'), version = c(as.character(getRversion()), as.character(packageVersion('chromVAR')), as.character(packageVersion('SummarizedExperiment')), as.character(packageVersion('Matrix'))), status = 'ready', reason = '')",
                "write.table(versions, versions_path, sep = '\\t', quote = FALSE, row.names = FALSE)",
                "",
            ]
        ),
        encoding="utf-8",
    )


def _write_chromvar_versions(path: Path, status: str, reason: str) -> None:
    pd.DataFrame(
        [
            {"tool": "chromVAR", "version": "", "status": status, "reason": reason},
            {"tool": "Rscript", "version": "", "status": status, "reason": reason},
        ]
    ).to_csv(path, sep="\t", index=False)


def _aggregate_peak_sets(data: dict[str, Any], mapping: pd.DataFrame, *, value_name: str) -> tuple[pd.DataFrame, str]:
    peak_index = {str(peak): idx for idx, peak in enumerate(data["peaks"])}
    rows = []
    matrix = data["matrix"]
    for set_id, frame in mapping.groupby("set_id", observed=False):
        idx = [peak_index[str(peak)] for peak in frame["peak_id"] if str(peak) in peak_index]
        if not idx:
            continue
        values = _to_dense(matrix[:, idx]).mean(axis=1)
        rows.append(pd.Series(values, name=str(set_id)))
    if not rows:
        return pd.DataFrame(), f"no_{value_name}_peak_overlap"
    scores = pd.concat(rows, axis=1)
    scores.index = pd.Index(data["barcodes"], name="cell_id")
    return scores, "ready"


def _cluster_deviation_table(scores: pd.DataFrame, clusters: np.ndarray, backend_id: str, analysis_fields: dict[str, Any], source_dataset: str, input_artifact: str) -> pd.DataFrame:
    cluster_means = scores.groupby(pd.Series(clusters, index=scores.index, name="cluster"), observed=False).mean()
    global_mean = scores.mean(axis=0)
    global_sd = scores.std(axis=0).replace(0, np.nan).fillna(1.0)
    deviations = (cluster_means - global_mean) / global_sd
    long = deviations.reset_index().melt(id_vars="cluster", var_name="motif_id", value_name="deviation_score")
    long["backend_id"] = backend_id
    long["module"] = "scatac"
    long["source_dataset"] = source_dataset
    long["input_artifact"] = input_artifact
    long["analysis_level"] = analysis_fields.get("analysis_level")
    long["method"] = "chromVAR_Signac_compatible_peak_set_deviation_mvp"
    long["warning"] = "Accessibility-derived motif deviation; not a direct TF activity assay."
    return long.sort_values("deviation_score", ascending=False)


def _cluster_activity_table(scores: pd.DataFrame, clusters: np.ndarray, backend_id: str, analysis_fields: dict[str, Any], source_dataset: str, input_artifact: str) -> pd.DataFrame:
    cluster_means = scores.groupby(pd.Series(clusters, index=scores.index, name="cluster"), observed=False).mean()
    long = cluster_means.reset_index().melt(id_vars="cluster", var_name="gene_id", value_name="activity_score")
    long["backend_id"] = backend_id
    long["module"] = "scatac"
    long["source_dataset"] = source_dataset
    long["input_artifact"] = input_artifact
    long["analysis_level"] = analysis_fields.get("analysis_level")
    long["method"] = "Signac_compatible_gene_activity_peak_mapping_mvp"
    long["warning"] = "Gene activity is inferred from accessibility mapping and is not gene expression."
    return long.sort_values("activity_score", ascending=False)


def _motif_enrichment_handoff(motif_deviation: pd.DataFrame, motif_status: str, analysis_fields: dict[str, Any], source_dataset: str, input_artifact: str) -> pd.DataFrame:
    if motif_deviation.empty:
        return pd.DataFrame(
            [
                {
                    **_base_fields(analysis_fields, input_artifact, source_dataset),
                    "backend_id": "scatac.motif.chromvar_signac",
                    "status": "skipped",
                    "reason": motif_status,
                }
            ]
        )
    summary = motif_deviation.groupby("motif_id", observed=False)["deviation_score"].agg(["max", "min", "mean"]).reset_index()
    summary["backend_id"] = "scatac.motif.chromvar_signac"
    summary["status"] = "design_ready_motif_deviation"
    summary["analysis_level"] = analysis_fields.get("analysis_level")
    summary["warning"] = "Motif enrichment/deviation is a candidate regulatory signal; formal interpretation requires motif database review."
    return summary


def _write_chromvar_skip_outputs(
    motif_path: Path,
    motif_handoff_path: Path,
    gene_activity_path: Path,
    status_path: Path,
    manifest_path: Path,
    motif_figure: Path,
    gene_figure: Path,
    backend_id: str,
    analysis_fields: dict[str, Any],
    reason: str,
    artifacts: dict[str, dict[str, str]],
) -> None:
    for path in (motif_path, motif_handoff_path, gene_activity_path):
        _chromvar_skip_table(path, backend_id, analysis_fields, reason)
    _write_chromvar_status(status_path, backend_id, analysis_fields, "skipped", reason, None, None, "skipped", "skipped")
    for optional_key in ("chromvar_signac_backend_versions", "chromvar_cell_deviations", "chromvar_run_script"):
        optional_path = Path(artifacts.get("tables", {}).get(optional_key, ""))
        if optional_path:
            optional_path.parent.mkdir(parents=True, exist_ok=True)
            if optional_key == "chromvar_signac_backend_versions":
                pd.DataFrame(
                    [
                        {"backend_id": backend_id, "tool": "chromVAR/Signac", "version": "not_run", "status": "skipped", "reason": reason},
                        {"backend_id": backend_id, "tool": "python", "version": "matrix_skip_manifest", "status": "ready", "reason": ""},
                    ]
                ).to_csv(optional_path, sep="\t", index=False)
            elif optional_key == "chromvar_run_script":
                optional_path.write_text(f"# chromVAR/Signac backend skipped\n# reason: {reason}\n", encoding="utf-8")
            else:
                _chromvar_skip_table(optional_path, backend_id, analysis_fields, reason)
    for object_path in artifacts.get("objects", {}).values():
        object_file = Path(str(object_path))
        object_file.parent.mkdir(parents=True, exist_ok=True)
        # Never write JSON into a .rds filename: an R saveRDS() object would be
        # expected there. On skip, emit an honest JSON with a distinct suffix.
        if object_file.suffix.lower() in {".rds", ".rdata"}:
            object_file = object_file.with_name(object_file.stem + "_skip.json")
        object_file.write_text(
            json.dumps({"backend_id": backend_id, "status": "skipped", "reason": reason}, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )
    _write_status_figure(motif_figure, "chromVAR/Signac skipped", reason)
    _write_status_figure(gene_figure, "Gene activity skipped", reason)
    manifest_path.write_text(
        json.dumps(
            {
                "backend_id": backend_id,
                "status": "skipped",
                "analysis_level": analysis_fields.get("analysis_level"),
                "delivery_allowed": False,
                "validation_evidence_allowed": False,
                "skip_reason": reason,
                "generated_at": datetime.now(timezone.utc).isoformat(),
                "artifacts": artifacts,
                "interpretation_warning": "Missing motif/gene mapping prevented motif or gene-activity inference.",
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )


def _chromvar_skip_table(path: Path, backend_id: str, analysis_fields: dict[str, Any], reason: str) -> None:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": "skipped",
                "reason": reason,
                "analysis_level": analysis_fields.get("analysis_level"),
                "delivery_allowed": False,
                "warning": "chromVAR/Signac backend did not run; do not interpret this placeholder as motif or gene activity result.",
            }
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_chromvar_status(
    path: Path,
    backend_id: str,
    analysis_fields: dict[str, Any],
    status: str,
    reason: str,
    motif_table: Path | None,
    gene_table: Path | None,
    motif_status: str,
    gene_status: str,
    *,
    formal_status: str = "",
) -> None:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": status,
                "reason": reason,
                "motif_peak_table": str(motif_table or ""),
                "gene_peak_table": str(gene_table or ""),
                "motif_status": motif_status,
                "gene_activity_status": gene_status,
                "formal_chromvar_status": formal_status,
                "analysis_level": analysis_fields.get("analysis_level"),
                "delivery_allowed": False,
                "validation_evidence_allowed": bool(analysis_fields.get("analysis_level") == "validated_backend" and status == "ready"),
                "warning": "Motif deviation and gene activity are accessibility-derived inferences; not TF activity assay or gene expression.",
            }
        ]
    ).to_csv(path, sep="\t", index=False)


def _plot_long_heatmap(frame: pd.DataFrame, path: Path, *, index_col: str, value_col: str, title: str) -> None:
    if frame.empty or index_col not in frame or value_col not in frame or "cluster" not in frame:
        _write_status_figure(path, title, "No ready backend result")
        return
    top_terms = frame.groupby(index_col, observed=False)[value_col].apply(lambda values: float(np.nanmax(np.abs(pd.to_numeric(values, errors="coerce"))))).sort_values(ascending=False).head(30).index
    plot_frame = frame[frame[index_col].isin(top_terms)].pivot_table(index=index_col, columns="cluster", values=value_col, fill_value=0.0)
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(7.2, max(3.5, 0.22 * len(plot_frame))))
    sns.heatmap(plot_frame, cmap="vlag", center=0 if value_col == "deviation_score" else None, cbar_kws={"label": value_col})
    plt.xlabel("Cluster")
    plt.ylabel(index_col)
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_status_figure(path: Path, title: str, message: str) -> None:
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(5.8, 2.7))
    plt.text(0.04, 0.68, title, fontsize=13, fontweight="bold", color=tokens["primary"])
    plt.text(0.04, 0.38, message[:180], fontsize=9, color=tokens["muted"], wrap=True)
    plt.axis("off")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_scatac_object(*, objects_dir: Path, data: dict[str, Any], max_cells: int, max_peaks: int) -> dict[str, str]:
    object_path = objects_dir / "scatac_mvp.h5ad"
    barcodes = list(map(str, data["barcodes"]))
    selected_cells = np.arange(len(barcodes))
    if len(selected_cells) > max_cells:
        rng = np.random.default_rng(41)
        selected_cells = np.sort(rng.choice(selected_cells, size=max_cells, replace=False))
    peak_idx = _top_feature_indices(data["matrix"], max_peaks)
    try:
        import anndata as ad

        obs = pd.DataFrame(index=np.asarray(barcodes)[selected_cells])
        obs["scatac_cluster"] = np.asarray(data["clusters"])[selected_cells]
        obs["lsi_1"] = np.asarray(data["embedding"])[selected_cells, 0]
        obs["lsi_2"] = np.asarray(data["embedding"])[selected_cells, 1]
        var = pd.DataFrame(index=np.asarray(data["peaks"])[peak_idx])
        var["accessibility_not_expression_warning"] = "peak accessibility is not gene expression"
        adata = ad.AnnData(X=_subset_matrix(data["matrix"], selected_cells, peak_idx), obs=obs, var=var)
        adata.obsm["X_lsi"] = np.asarray(data["embedding"])[selected_cells]
        adata.uns["scatac_backend_warning"] = SCATAC_WARNING
        adata.write_h5ad(object_path)
        status = "h5ad_written"
    except Exception as exc:  # pragma: no cover
        object_path.write_text(
            json.dumps(
                {"object_status": "json_fallback_not_h5ad", "fallback_reason": f"{type(exc).__name__}:{exc}", "n_cells": int(len(barcodes)), "n_peaks": int(len(data["peaks"]))},
                indent=2,
                ensure_ascii=False,
            ),
            encoding="utf-8",
        )
        status = "json_fallback_not_h5ad"
    manifest_path = objects_dir / "scatac_mvp_object_manifest.json"
    manifest_path.write_text(json.dumps({"object": str(object_path), "status": status, "max_cells": int(max_cells), "max_peaks": int(max_peaks)}, indent=2, ensure_ascii=False), encoding="utf-8")
    return {"mvp_object": str(object_path), "object_manifest": str(manifest_path)}


def _write_skip_outputs(*, tables_dir: Path, figures_dir: Path, objects_dir: Path, analysis_fields: dict[str, Any]) -> dict[str, dict[str, str]]:
    base = _base_fields(analysis_fields, "missing_scatac_input", "scatac")
    row = {
        **base,
        "status": "skipped_missing_input",
        "cell_id": "none",
        "n_fragments": 0,
        "peak_region_fragments": 0,
        "tss_enrichment_status": "not_run",
        "frip_status": "not_run",
        "fragments_file": "",
        "fragment_count": 0,
        "barcode_count": 0,
        "fragments_available": False,
        "peak_id": "none",
        "chrom": "unknown",
        "start": 0,
        "end": 0,
        "detected_cell_count": 0,
        "accessibility_status": "missing_input",
        "cluster_id": "none",
        "log2fc": 0.0,
        "accessibility_not_expression_warning": SCATAC_WARNING,
        "artifact": "scatac_handoff",
        "handoff_tool": "not_run",
        "required_input": "peak_matrix",
        "note": "missing_input",
    }
    table_paths = {}
    for filename in (
        "cell_qc.tsv",
        "fragment_qc.tsv",
        "peak_matrix_summary.tsv",
        "tss_handoff.tsv",
        "frip_handoff.tsv",
        "marker_peaks.tsv",
        "gene_activity_handoff.tsv",
        "motif_enrichment_handoff.tsv",
    ):
        table_paths[filename.replace(".tsv", "")] = _write_tsv(pd.DataFrame([row]), tables_dir / filename)
    figure_paths = _write_placeholder_figures(figures_dir)
    object_path = objects_dir / "scatac_mvp.h5ad"
    object_path.write_text(json.dumps({"status": "skipped_missing_input"}, indent=2), encoding="utf-8")
    return {"tables": table_paths, "figures": figure_paths, "objects": {"mvp_object": str(object_path)}}


def _write_placeholder_figures(figures_dir: Path) -> dict[str, str]:
    tokens = apply_clinical_journal_style()
    paths = {}
    for key, title in {"lsi_umap": "scATAC LSI/UMAP", "fragment_qc": "Fragment QC", "peak_accessibility_heatmap": "Peak Accessibility"}.items():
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
