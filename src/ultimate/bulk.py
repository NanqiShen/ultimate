from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import shutil
import subprocess
from dataclasses import dataclass, field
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
from ultimate.env_router import resolve_packaged_asset, resolve_rscript
from ultimate.backend_registry import build_backend_plan, enrich_backend_plan_for_run, write_backend_plan_table
from ultimate.constants import MODULE_SPECS
from ultimate.modules.common import (
    handoff_plan,
    known_limitations,
    write_module_methods_fragment,
    write_module_qc_manifest,
    write_module_report_bundle,
    write_mvp_figures,
    write_mvp_object,
    write_mvp_tables,
    write_tool_coverage_table,
)
from ultimate import methylation_backend as methylation, proteomics_backend as proteomics
from ultimate.nonrna_inputs import MODULES as NONRNA_MODULES, remote_nonrna_key
from ultimate.nonrna_statistics import fdr as observed_fdr, write_table
from ultimate.wgcna_backend import run_wgcna
from ultimate.plot_style import apply_clinical_journal_style, continuous_cmap, save_figure
from ultimate.rnaseq_de_backend import run_rnaseq_de_backend, rnaseq_de_backend_requested
from ultimate.clinical_prognosis import feature_associations, run_clinical_prognosis
from ultimate.prognosis_inputs import (
    CLINICAL_KEYS, MATRIX_KEYS, MODULES as PROGNOSIS_MODULES, cohort_path, discovery_spec, remote_prognosis_key,
)


BULK_MODULES = {
    "rnaseq",
    "methylation",
    "proteomics",
    "publicdb",
    "wgcna",
    "single_gene",
    "clinical_assoc",
}

BULK_PYTHON_REQUIREMENTS = {
    "rnaseq": ("numpy", "pandas", "matplotlib", "seaborn"),
    "methylation": ("numpy", "pandas", "matplotlib", "seaborn"),
    "proteomics": ("numpy", "pandas", "matplotlib", "seaborn"),
    "publicdb": ("numpy", "pandas", "matplotlib", "seaborn"),
    "wgcna": ("numpy", "pandas", "matplotlib", "seaborn", "sklearn"),
    "single_gene": ("numpy", "pandas", "matplotlib", "seaborn"),
    "clinical_assoc": ("numpy", "pandas", "matplotlib", "seaborn"),
}


@dataclass(frozen=True)
class BulkInputs:
    matrix: pd.DataFrame
    clinical: pd.DataFrame
    source: str
    warnings: tuple[str, ...]
    ingestion_evidence: dict[str, Any] = field(default_factory=dict)


def is_bulk_module(module_name: str) -> bool:
    return module_name in BULK_MODULES


def run_bulk_module(
    *,
    module_name: str,
    config: dict[str, Any],
    output_dir: Path,
    samples: pd.DataFrame,
) -> dict[str, Any]:
    module_dir = output_dir
    figures_dir = module_dir / "results" / "figures" / module_name
    tables_dir = module_dir / "results" / "tables" / module_name
    objects_dir = module_dir / "objects" / module_name
    reports_dir = module_dir / "reports" / module_name
    logs_dir = module_dir / "logs"
    for directory in (figures_dir, tables_dir, objects_dir, reports_dir, logs_dir):
        directory.mkdir(parents=True, exist_ok=True)

    module_cfg = (config.get("modules") or {}).get(module_name) or {}
    working_cfg = dict(module_cfg)
    if remote := remote_nonrna_key(config, module_name):
        return _blocked_bulk_manifest(module_name, f"remote_url_not_allowed:{remote}", tables_dir, reports_dir)
    if module_name in PROGNOSIS_MODULES:
        remote = remote_prognosis_key(config, module_name)
        if remote:
            return _blocked_prognosis_manifest(module_name, remote, tables_dir, reports_dir)
        if module_name == "publicdb" and (discovery := discovery_spec(config, working_cfg)):
            working_cfg["input_matrix"] = cohort_path(discovery, MATRIX_KEYS)
            working_cfg["clinical_table"] = cohort_path(discovery, CLINICAL_KEYS)
    raw_cfg = working_cfg.get("raw") if isinstance(working_cfg.get("raw"), dict) else {}
    if _is_raw_qc_disabled_matrix(working_cfg.get("input_matrix")):
        working_cfg.pop("input_matrix", None)
    if _is_raw_qc_disabled_matrix(raw_cfg.get("output_matrix")):
        raw_cfg = dict(raw_cfg)
        raw_cfg.pop("output_matrix", None)
        working_cfg["raw"] = raw_cfg

    design = config.get("design") or {}
    input_matrix = working_cfg.get("input_matrix")
    pre_tximport_artifacts: dict[str, str] = {}
    quant_dir_cfg = working_cfg.get("salmon_quant_dir") or working_cfg.get("quant_dir")
    quant_files_cfg = working_cfg.get("quant_files")
    if (
        module_name == "rnaseq"
        and not input_matrix
        and not working_cfg.get("matrix_path")
        and not working_cfg.get("tximport_rds")
        and (quant_dir_cfg or quant_files_cfg)
        and (working_cfg.get("tx2gene") or working_cfg.get("gtf"))
    ):
        from ultimate.tximport_backend import run_salmon_tximport

        tx_out = tables_dir / "tximport"
        tx_res = run_salmon_tximport(
            output_dir=tx_out,
            quant_dir=Path(str(quant_dir_cfg)) if quant_dir_cfg else None,
            quant_files=Path(str(quant_files_cfg)) if quant_files_cfg else None,
            tx2gene=Path(str(working_cfg["tx2gene"])) if working_cfg.get("tx2gene") else None,
            gtf=Path(str(working_cfg["gtf"])) if working_cfg.get("gtf") else None,
            counts_from_abundance=str(working_cfg.get("counts_from_abundance", "no")),
            analysis_level=str(working_cfg.get("analysis_level") or "validated_backend"),
            module_cfg=working_cfg,
        )
        tx_arts = tx_res.get("artifacts") if isinstance(tx_res.get("artifacts"), dict) else {}
        if tx_res.get("status") == "ready" and tx_arts.get("counts_gene"):
            input_matrix = str(tx_arts["counts_gene"])
            working_cfg["input_matrix"] = input_matrix
            if tx_arts.get("tximport_rds"):
                working_cfg["tximport_rds"] = str(tx_arts["tximport_rds"])
                pre_tximport_artifacts["tximport_rds"] = str(tx_arts["tximport_rds"])
            pre_tximport_artifacts["counts_gene"] = input_matrix
            pre_tximport_artifacts["tximport_manifest"] = str(tx_res.get("manifest_path", tx_out / "tximport_manifest.json"))

    require_real_inputs_for_production(config, module_name, working_cfg, input_matrix)
    inputs = _load_bulk_inputs(module_name, working_cfg, samples)
    level = classify_analysis_level(
        requested_level=working_cfg.get("analysis_level"),
        input_path=input_matrix,
        is_demo=_module_is_demo(config, working_cfg),
        is_stub=inputs.source == "demo_generated_matrix",
    )
    level_fields = level.to_manifest_fields()
    artifacts = {"tables": {}, "figures": {}, "objects": {}}
    warnings = list(inputs.warnings)
    method_details = {}
    if module_name in NONRNA_MODULES and (inputs.matrix.index.has_duplicates or inputs.matrix.columns.has_duplicates):
        return _blocked_bulk_manifest(module_name, "duplicate_feature_or_sample_id", tables_dir, reports_dir)
    if module_name == "proteomics":
        raw, logged, matrix, method_details = proteomics.prepare_abundance(inputs.matrix, working_cfg)
        group = _validated_two_group_columns(matrix, samples, design, min_per_group=2)
        qc_tables, qc_figures = proteomics.write_abundance_qc(raw, logged, matrix, group, method_details, tables_dir, figures_dir)
        artifacts["tables"].update(qc_tables)
        artifacts["figures"].update(qc_figures)
    elif module_name == "methylation":
        matrix, qc_tables, qc_figures, reason = methylation.prepare_beta(
            inputs.matrix, samples, str(design.get("condition_column", "condition")), working_cfg, tables_dir, figures_dir,
        )
        if reason:
            return _blocked_bulk_manifest(module_name, reason, tables_dir, reports_dir, qc_tables)
        artifacts["tables"].update(qc_tables)
        artifacts["figures"].update(qc_figures)
    else:
        matrix = _normalize_matrix(module_name, inputs.matrix)
    stats = _differential_stats(matrix, samples, design, observed_only=module_name in NONRNA_MODULES)
    if "counts_gene" in pre_tximport_artifacts:
        artifacts["tables"]["counts_gene"] = pre_tximport_artifacts["counts_gene"]
    if "tximport_manifest" in pre_tximport_artifacts:
        artifacts["tables"]["tximport_manifest"] = pre_tximport_artifacts["tximport_manifest"]
    if "tximport_rds" in pre_tximport_artifacts:
        artifacts["objects"]["tximport_rds"] = pre_tximport_artifacts["tximport_rds"]
    backend_plan_base = build_backend_plan(module_name, config)
    active_backend_ids = {str(row.get("backend_id")) for row in backend_plan_base.get("active_backends", []) if isinstance(row, dict)}

    artifacts["tables"].update(_write_common_tables(module_name, matrix, stats, samples, inputs, tables_dir))
    if module_name == "rnaseq":
        artifacts["tables"].update(_rnaseq_tables(matrix, stats, tables_dir))
    artifacts["figures"].update(_write_common_figures(module_name, matrix, stats, samples, figures_dir, design))
    artifacts["figures"].update(_write_module_figures(module_name, matrix, stats, samples, inputs, figures_dir, working_cfg, inputs.clinical))
    prognosis = {}
    if module_name in PROGNOSIS_MODULES:
        prognosis_matrix = inputs.matrix if inputs.source != "demo_generated_matrix" else matrix
        clinical_tables, clinical_figures, prognosis = run_clinical_prognosis(
            module_name, prognosis_matrix, stats, inputs.clinical, samples, config, working_cfg,
            output_dir, tables_dir, figures_dir, str(level_fields.get("analysis_level") or "smoke_backend"),
        )
        artifacts["tables"].update(clinical_tables)
        artifacts["figures"].update(clinical_figures)
    artifacts["objects"].update(_write_bulk_objects(module_name, matrix, stats, inputs, objects_dir))
    backend_execution: list[dict[str, Any]] = []
    rnaseq_de_result: dict[str, Any] | None = None
    proteomics_limma_result: dict[str, Any] | None = None
    methylation_dmp_result: dict[str, Any] | None = None
    wgcna_result: dict[str, Any] | None = None
    if module_name == "rnaseq" and rnaseq_de_backend_requested(working_cfg):
        backend_samplesheet = _write_backend_samplesheet(samples, tables_dir)
        rnaseq_de_result = run_rnaseq_de_backend(
            counts_path=_rnaseq_counts_path(working_cfg, inputs),
            samplesheet_path=backend_samplesheet,
            tables_dir=tables_dir,
            figures_dir=figures_dir,
            objects_dir=objects_dir,
            design=design,
            analysis_level=str(level_fields.get("analysis_level") or "smoke_backend"),
            module_cfg=working_cfg,
        )
        backend_execution.append(
            {
                "backend_id": rnaseq_de_result["backend_id"],
                "status": rnaseq_de_result["status"],
                "analysis_level": rnaseq_de_result["analysis_level"],
                "skip_reason": rnaseq_de_result["skip_reason"],
            }
        )
        de_artifacts = rnaseq_de_result.get("artifacts") if isinstance(rnaseq_de_result.get("artifacts"), dict) else {}
        for key in ("de_results", "deseq2_edgeR_de_results", "de_backend_status", "de_backend_versions", "manifest", "counts_gene", "tximport_manifest"):
            if key in de_artifacts:
                artifacts["tables"][key] = str(de_artifacts[key])
        for key in ("volcano", "top_gene_heatmap"):
            if key in de_artifacts:
                artifacts["figures"][f"de_backend_{key}"] = str(de_artifacts[key])
        if "rds" in de_artifacts:
            artifacts["objects"]["rnaseq_de_backend_rds"] = str(de_artifacts["rds"])
        if "tximport_rds" in de_artifacts:
            artifacts["objects"]["tximport_rds"] = str(de_artifacts["tximport_rds"])
    if module_name == "proteomics" and "proteomics.de.limma_optional" in active_backend_ids:
        proteomics_limma_result = _run_nonrna_limma(
            module_name="proteomics",
            matrix=matrix,
            samples=samples,
            design=design,
            tables_dir=tables_dir,
            figures_dir=figures_dir,
            objects_dir=objects_dir,
            analysis_fields=level_fields,
            options=working_cfg,
            config=config,
        )
        backend_execution.append(_bulk_backend_execution_row(proteomics_limma_result, level_fields))
        _merge_backend_artifacts(artifacts, proteomics_limma_result.get("artifacts", {}))
    if module_name == "methylation" and "methylation.dmp.limma_beta" in active_backend_ids:
        methylation_dmp_result = _run_nonrna_limma(
            module_name="methylation",
            matrix=matrix,
            samples=samples,
            design=design,
            tables_dir=tables_dir,
            figures_dir=figures_dir,
            objects_dir=objects_dir,
            analysis_fields=level_fields,
            options=working_cfg,
            config=config,
        )
        backend_execution.append(_bulk_backend_execution_row(methylation_dmp_result, level_fields))
        _merge_backend_artifacts(artifacts, methylation_dmp_result.get("artifacts", {}))
    if module_name == "proteomics":
        display = stats
        if proteomics_limma_result and proteomics_limma_result["status"] == "ready":
            display = pd.read_csv(artifacts["tables"]["limma_de_results"], sep="\t", dtype={"protein_id": str})
            display["feature_id"] = display["protein_id"]
            display["log2FC"] = display["log2_abundance_delta"]
        artifacts["tables"].update(proteomics.write_protein_results(matrix, display, working_cfg, tables_dir))
    if module_name == "methylation":
        if methylation_dmp_result is None:
            artifacts["tables"]["annotation_ready_dmp"] = write_table(
                stats.assign(probe_id=stats["feature_id"]), tables_dir, "annotation_ready_dmp")
        if "methylation_dmr_results" not in artifacts["tables"]:
            reason = "missing_probe_annotation" if not working_cfg.get("probe_annotation") else "dmp_backend_not_ready"
            artifacts["tables"]["methylation_dmr_results"] = write_table(
                pd.DataFrame([{"status": "skipped", "reason": reason}]), tables_dir, "methylation_dmr_results")
    if module_name == "wgcna":
        wgcna_result = run_wgcna(matrix, inputs.clinical, tables_dir, figures_dir, objects_dir, config,
                                working_cfg, design, analysis_level=level_fields["analysis_level"])
        wgcna_result["backend_id"] = "wgcna.blockwiseModules"
        backend_execution.append(_bulk_backend_execution_row(wgcna_result, level_fields))
        _merge_backend_artifacts(artifacts, wgcna_result["artifacts"])
        warnings.extend(wgcna_result.get("warnings", []))
    executed = {"proteomics": proteomics_limma_result, "methylation": methylation_dmp_result,
                "wgcna": wgcna_result, "rnaseq": rnaseq_de_result}.get(module_name)
    if executed:
        method_details.update(backend_status=executed["status"], **executed.get("methods", {}))
        method_details.setdefault("backend", executed["backend_id"])
        if module_name == "wgcna" and executed["status"] == "ready":
            method_details["testing"] = "WGCNA::blockwiseModules; Pearson module–trait correlations with BH FDR"
        if module_name == "rnaseq" and executed["status"] == "ready":
            method_details["testing"] = executed["backend_id"]
    _write_method_summary(Path(artifacts["tables"]["method_summary"]), module_name, inputs.source, stats, method_details)
    if module_name == "rnaseq" or (module_name == "proteomics" and
                                  (not proteomics_limma_result or proteomics_limma_result["status"] == "ready")):
        de_table_key = next(
            (key for key in ("de_results", "limma_de_results", "dmp_limma_results", "differential_results") if key in artifacts["tables"]),
            None,
        )
        if de_table_key:
            enrichment = _run_local_enrichment(
                config=config,
                module_name=module_name,
                de_table_path=Path(str(artifacts["tables"][de_table_key])),
                output_dir=output_dir,
                analysis_level=str(level_fields.get("analysis_level") or "smoke_backend"),
            )
            if module_name == "proteomics" and enrichment.get("status") != "ready":
                enrichment = proteomics.proteomics_ora(
                    display, config, tables_dir, figures_dir, level_fields["analysis_level"],
                ) or enrichment
            for key, path_str in (enrichment.get("artifacts") or {}).items():
                if key in {"enrichment_dotplot", "enrichment_gsea_curve"}:
                    if Path(path_str).is_file():
                        artifacts["figures"][key] = str(path_str)
                else:
                    artifacts["tables"][key] = str(path_str)
            artifacts.setdefault("enrichment", {}).update(
                {"status": enrichment.get("status"), "reason": enrichment.get("reason", ""), "engine": enrichment.get("engine", "")}
            )
    artifacts["tables"].update(
        write_mvp_tables(
            module_name=module_name,
            tables_dir=tables_dir,
            matrix=matrix,
            stats=stats,
            samples=samples,
            analysis_fields=level_fields,
            run_id=_run_id(config, module_name),
            source_dataset=_source_dataset(config, module_name),
            input_artifact=str(input_matrix or inputs.source),
            input_modality=module_name,
        )
    )
    artifacts["figures"].update(write_mvp_figures(module_name=module_name, figures_dir=figures_dir, matrix=matrix))
    artifacts["objects"].update(write_mvp_object(module_name=module_name, objects_dir=objects_dir, matrix=matrix, stats=stats))
    artifacts["reports"] = {"methods_fragment": write_module_methods_fragment(module_name, reports_dir)}
    artifacts["tables"]["tool_coverage"] = write_tool_coverage_table(module_name, tables_dir)
    artifacts["tables"]["backend_plan"] = str(write_backend_plan_table(module_name, config, tables_dir))
    backend_plan = enrich_backend_plan_for_run(
        backend_plan_base,
        analysis_level=str(level_fields.get("analysis_level") or "smoke_backend"),
        delivery_allowed=bool(level_fields.get("delivery_allowed") is True),
        validation_evidence_allowed=bool(level_fields.get("validation_evidence_allowed") is True),
    )
    if backend_execution:
        backend_execution_path = tables_dir / "backend_execution.tsv"
        pd.DataFrame(backend_execution).to_csv(backend_execution_path, sep="\t", index=False)
        artifacts["tables"]["backend_execution"] = str(backend_execution_path)

    module_status = "complete_python_bulk_backend"
    skip_reasons: list[str] = []
    if prognosis.get("status") == "skipped":
        skip_reasons.append(str(prognosis.get("reason") or "survival_not_ready"))
        if module_name == "single_gene" and prognosis.get("reason", "").startswith(("target_gene_not_found", "target_gene_ambiguous")):
            module_status = "skipped"
            level_fields.update(delivery_allowed=False, validation_evidence_allowed=False, non_delivery_reason=skip_reasons[-1])
    if rnaseq_de_result is not None and rnaseq_de_result.get("status") != "ready":
        module_status = f"partial:rnaseq_de_backend_{rnaseq_de_result.get('status')}"
        skip_reasons.append(str(rnaseq_de_result.get("skip_reason") or "rnaseq_de_backend_not_ready"))
    if proteomics_limma_result is not None and proteomics_limma_result.get("status") != "ready":
        module_status = f"partial:proteomics_limma_backend_{proteomics_limma_result.get('status')}"
        skip_reasons.append(str(proteomics_limma_result.get("skip_reason") or "proteomics_limma_backend_not_ready"))
    if wgcna_result is not None and wgcna_result["status"] != "ready":
        skip_reasons.append(wgcna_result["skip_reason"])
        if not level_fields.get("is_demo"):
            module_status = "skipped"
            level_fields.update(delivery_allowed=False, validation_evidence_allowed=False, non_delivery_reason=skip_reasons[-1])
    if methylation_dmp_result is not None and methylation_dmp_result.get("status") != "ready":
        module_status = f"partial:methylation_dmp_backend_{methylation_dmp_result.get('status')}"
        skip_reasons.append(str(methylation_dmp_result.get("skip_reason") or "methylation_dmp_backend_not_ready"))

    artifacts["tables"]["module_qc_manifest"] = write_module_qc_manifest(
        module_name=module_name,
        tables_dir=tables_dir,
        status=module_status,
        artifacts=artifacts,
        analysis_fields=level_fields,
        warnings=warnings,
        skip_reasons=skip_reasons,
    )

    module_manifest = {
        "module": module_name,
        "title_cn": MODULE_SPECS[module_name].title_cn,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "status": module_status,
        **level_fields,
        "backend": {
            "primary": "python",
            "selected_backend_id": backend_plan["selected_backend_id"],
            "selected_backend_status": backend_plan["selected_backend_status"],
            "backend_role": backend_plan["selected_backend_role"],
            "resource_profile": backend_plan["backend_resource_profile"],
            "optional_r_entrypoint": module_cfg.get("r_entrypoint", f"scripts/R/{module_name}.R"),
            "python_requirements": list(BULK_PYTHON_REQUIREMENTS[module_name]),
        },
        "backend_plan": backend_plan,
        "backend_execution": backend_execution,
        "rnaseq_de_backend": rnaseq_de_result or {"backend_id": "rnaseq.de.deseq2_edger", "status": "not_requested"},
        "proteomics_limma_backend": proteomics_limma_result or {"backend_id": "proteomics.de.limma_optional", "status": "not_requested"},
        "methylation_dmp_backend": methylation_dmp_result or {"backend_id": "methylation.dmp.limma_beta", "status": "not_requested"},
        "backend_id": backend_plan["selected_backend_id"],
        "backend_status": backend_plan["selected_backend_status"],
        "backend_analysis_level": backend_plan["backend_analysis_level"],
        "backend_delivery_allowed": backend_plan["backend_delivery_allowed"],
        "backend_validation_evidence_allowed": backend_plan["backend_validation_evidence_allowed"],
        "backend_skip_reason": backend_plan["backend_skip_reason"],
        "backend_resource_profile": backend_plan["backend_resource_profile"],
        "backend_slurm_job_id": backend_plan["backend_slurm_job_id"],
        "formal_backend": {
            "primary": "python",
            "r_entrypoint": module_cfg.get("r_entrypoint", f"scripts/R/{module_name}.R"),
            "status": "python_bulk_backend_complete_r_optional",
        },
        "input_matrix": working_cfg.get("input_matrix") or inputs.source,
        "input_source": inputs.source,
        "input_checksum": inputs.ingestion_evidence.get("input_sha256", ""),
        "input_checksums": inputs.ingestion_evidence.get("files", {}),
        "raw_dimensions": inputs.ingestion_evidence.get("raw_dimensions", {"n_features": int(matrix.shape[0]), "n_samples": int(matrix.shape[1])}),
        "ingestion_evidence": inputs.ingestion_evidence,
        "n_features": int(matrix.shape[0]),
        "n_samples": int(matrix.shape[1]),
        "n_clinical_rows": int(inputs.clinical.shape[0]),
        "artifacts": artifacts,
        "limitations": list(known_limitations(module_name)),
        "handoff": handoff_plan(module_name),
        "reproducible_command": f"ultimate run --config {config.get('_config_path', '<config.yaml>')}",
        "warnings": warnings,
        "skip_reasons": skip_reasons,
    }
    if prognosis:
        module_manifest["prognosis"] = prognosis
        module_manifest["survival_status"] = prognosis["status"]
    if module_name == "publicdb":
        module_manifest["restricted_resources"] = {
            "CIBERSORT": "requires user-provided licensed signature/script; open signature-score fallback is used",
        }
    artifacts["reports"].update(write_module_report_bundle(module_manifest, reports_dir))
    manifest_path = tables_dir / "module_manifest.json"
    module_manifest["manifest_path"] = str(manifest_path)
    manifest_path.write_text(json.dumps(module_manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    write_module_report_bundle(module_manifest, reports_dir)
    return module_manifest


def _blocked_prognosis_manifest(module_name: str, key: str, tables_dir: Path, reports_dir: Path) -> dict:
    reason = f"remote_url_not_allowed:{key}"
    status_path = tables_dir / "survival_status.tsv"
    pd.DataFrame([{"status": "blocked", "reason": reason}]).to_csv(status_path, sep="\t", index=False)
    path = tables_dir / "module_manifest.json"
    manifest = dict(
        module=module_name, title_cn=MODULE_SPECS[module_name].title_cn, status="blocked",
        analysis_level="smoke_backend", delivery_allowed=False, validation_evidence_allowed=False,
        non_delivery_reason=reason, skip_reasons=[reason], warnings=[], manifest_path=str(path),
        artifacts={"tables": {"survival_status": str(status_path)}, "figures": {}, "objects": {}, "reports": {}},
        prognosis={"status": "blocked", "reason": reason},
    )
    manifest["artifacts"]["reports"].update(write_module_report_bundle(manifest, reports_dir))
    path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest


def _blocked_bulk_manifest(module_name, reason, tables_dir, reports_dir, tables=None):
    status = write_table(pd.DataFrame([{"status": "blocked", "reason": reason}]), tables_dir, "bulk_input_status")
    path = tables_dir / "module_manifest.json"
    manifest = dict(
        module=module_name, title_cn=MODULE_SPECS[module_name].title_cn, status="blocked",
        analysis_level="smoke_backend", delivery_allowed=False, validation_evidence_allowed=False,
        non_delivery_reason=reason, skip_reasons=[reason], warnings=[], manifest_path=str(path),
        artifacts={"tables": {**(tables or {}), "bulk_input_status": status}, "figures": {}, "objects": {}, "reports": {}},
        limitations=list(known_limitations(module_name)), handoff=handoff_plan(module_name),
    )
    manifest["artifacts"]["tables"]["module_qc_manifest"] = write_module_qc_manifest(
        module_name=module_name, tables_dir=tables_dir, status="blocked", artifacts=manifest["artifacts"],
        analysis_fields=manifest, warnings=[], skip_reasons=[reason],
    )
    manifest["artifacts"]["reports"].update(write_module_report_bundle(manifest, reports_dir))
    path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest


def bulk_requirement_checks(module_name: str) -> dict[str, bool]:
    return {pkg: importlib.util.find_spec(pkg) is not None for pkg in BULK_PYTHON_REQUIREMENTS.get(module_name, ())}


def _configuration_run_mode(config: dict[str, Any]) -> str:
    project = config.get("project") or {}
    return str(project.get("run_mode") or "interactive").strip().lower()


def _declared_demo(config: dict[str, Any], module_cfg: dict[str, Any]) -> bool:
    """True only when the operator explicitly declared demo data."""
    return _module_is_demo(config, module_cfg) is True


def require_real_inputs_for_production(
    config: dict[str, Any],
    module_name: str,
    module_cfg: dict[str, Any],
    input_matrix: Any,
) -> None:
    """Refuse to fabricate a matrix for a production run.

    Demo matrices are acceptable for interactive smoke runs and for modules the
    operator explicitly marks ``is_demo``. A production run that silently falls
    back to generated numbers would produce delivery-looking artefacts with no
    evidence behind them.
    """
    if _configuration_run_mode(config) != "production":
        return
    if _declared_demo(config, module_cfg):
        return
    candidates = (
        ("input_matrix", input_matrix),
        ("raw.output_matrix", (module_cfg.get("raw") or {}).get("output_matrix")),
        ("matrix_path", module_cfg.get("matrix_path")),
    )
    for field, value in candidates:
        if value and Path(str(value)).expanduser().is_file():
            return
    declared = ", ".join(str(value) for _, value in candidates if value) or "no matrix path declared"
    raise ValueError(
        f"module {module_name!r} is configured for run_mode=production but no real input matrix exists "
        f"({declared}); refusing to generate a demo matrix. Provide the upstream matrix, "
        f"declare is_demo=true, or run with --run-mode interactive."
    )


def _module_is_demo(config: dict[str, Any], module_cfg: dict[str, Any]) -> bool | None:
    if "is_demo" in module_cfg:
        return bool(module_cfg.get("is_demo"))
    project = config.get("project") or {}
    if "is_demo" in project:
        return bool(project.get("is_demo"))
    return None


def _run_id(config: dict[str, Any], module_name: str) -> str:
    if config.get("_run_id"):
        return str(config["_run_id"])
    project = config.get("project") or {}
    return str(project.get("job_id") or project.get("name") or module_name)


def _source_dataset(config: dict[str, Any], module_name: str) -> str:
    project = config.get("project") or {}
    return str(project.get("name") or project.get("job_id") or module_name)


def _load_bulk_inputs(module_name: str, module_cfg: dict[str, Any], samples: pd.DataFrame) -> BulkInputs:
    warnings: list[str] = []
    matrix_path = _first_existing_path(
        module_cfg.get("input_matrix"),
        ((module_cfg.get("raw") or {}).get("output_matrix")),
        module_cfg.get("matrix_path"),
    )
    ingestion_evidence: dict[str, Any] = {}
    if matrix_path is not None:
        matrix = _read_matrix(matrix_path, fill_missing=module_name not in (PROGNOSIS_MODULES | NONRNA_MODULES))
        source = str(matrix_path)
        raw_p = Path(matrix_path).resolve()
        raw_features = int(matrix.shape[0])
        raw_samples = int(matrix.shape[1])
        h = hashlib.sha256()
        with raw_p.open("rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                h.update(chunk)
        mat_sha = h.hexdigest()
        ingestion_evidence = {
            "module": module_name,
            "route": "salmon" if "salmon" in str(raw_p).lower() or "counts_raw" in str(raw_p).lower() else "bulk",
            "input_matrix": str(raw_p),
            "input_path": str(raw_p),
            "input_sha256": mat_sha,
            "input_checksum": mat_sha,
            "raw_dimensions": {"n_features": raw_features, "n_samples": raw_samples},
            "n_features": raw_features,
            "n_samples": raw_samples,
            "samples": [str(c) for c in matrix.columns],
            "files": {
                str(raw_p): mat_sha,
                raw_p.name: mat_sha,
            },
            "file_records": [
                {
                    "role": "counts_matrix",
                    "path": str(raw_p),
                    "name": raw_p.name,
                    "sha256": mat_sha,
                }
            ],
        }
    else:
        matrix = _demo_matrix(module_name, samples)
        source = "demo_generated_matrix"
        warnings.append("input_matrix_missing_demo_generated")

    clinical_path = _first_existing_path(module_cfg.get("clinical_table"), (module_cfg.get("raw") or {}).get("clinical_table"))
    if clinical_path is not None:
        clinical = pd.read_csv(clinical_path, sep=None, engine="python", dtype={"sample_id": str})
    else:
        clinical = samples.copy() if module_name in (PROGNOSIS_MODULES | {"wgcna"}) else _clinical_from_samples(samples, matrix)
        if module_name in PROGNOSIS_MODULES:
            warnings.append("clinical_table_missing_sample_metadata_used")
    if module_name == "wgcna" and clinical_path is not None and "sample_id" in clinical and "sample_id" in samples:
        clinical["sample_id"] = clinical["sample_id"].astype(str)
        metadata = samples.assign(sample_id=samples["sample_id"].astype(str))
        extra = ["sample_id", *[column for column in clinical if column not in metadata]]
        clinical = metadata.merge(clinical[extra], on="sample_id", how="left")
    if module_name not in PROGNOSIS_MODULES:
        matrix = _align_matrix_to_samples(matrix, samples)
    return BulkInputs(matrix=matrix, clinical=clinical, source=source, warnings=tuple(warnings), ingestion_evidence=ingestion_evidence)


def _first_existing_path(*values: Any) -> Path | None:
    for value in values:
        if not value:
            continue
        path = Path(value)
        if path.exists():
            return path
    return None


def _is_raw_qc_disabled_matrix(value: Any) -> bool:
    if not value:
        return False
    path = Path(str(value))
    if not path.is_file() or path.suffix.lower() not in {".tsv", ".txt", ".csv"}:
        return False
    try:
        sep = "," if path.suffix.lower() == ".csv" else "\t"
        head = pd.read_csv(path, sep=sep, nrows=3)
    except Exception:
        return False
    return {"status", "note"}.issubset(head.columns) and "raw_qc_disabled" in set(head["status"].astype(str))


def _read_matrix(path: Path, *, fill_missing: bool = True) -> pd.DataFrame:
    frame = pd.read_csv(path, sep=None, engine="python")
    if "feature_id" in frame.columns:
        frame = frame.set_index("feature_id")
    else:
        frame = frame.set_index(frame.columns[0])
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    numeric.index = numeric.index.astype(str)
    return numeric.fillna(0.0) if fill_missing else numeric


def _demo_matrix(module_name: str, samples: pd.DataFrame) -> pd.DataFrame:
    sample_ids = list(samples["sample_id"].astype(str)) if "sample_id" in samples.columns else ["CTRL_1", "CTRL_2", "TRT_1", "TRT_2"]
    rng = np.random.default_rng(42)
    prefix = {
        "rnaseq": "GENE",
        "methylation": "cg",
        "proteomics": "PROT",
        "publicdb": "PUBGENE",
        "wgcna": "WGCNA",
        "single_gene": "GENE",
        "clinical_assoc": "CLIN",
    }.get(module_name, "FEATURE")
    features = [f"{prefix}_{idx:04d}" for idx in range(1, 81)]
    if module_name == "single_gene":
        features[0] = "TP53"
    if module_name == "methylation":
        values = rng.beta(a=2.0, b=3.0, size=(len(features), len(sample_ids)))
        values[:12, len(sample_ids) // 2 :] = np.clip(values[:12, len(sample_ids) // 2 :] + 0.18, 0, 1)
    elif module_name == "rnaseq":
        values = rng.negative_binomial(n=30, p=0.35, size=(len(features), len(sample_ids))).astype(float)
        values[:12, len(sample_ids) // 2 :] *= 1.8
    else:
        values = rng.normal(loc=7.0, scale=1.0, size=(len(features), len(sample_ids)))
        values[:12, len(sample_ids) // 2 :] += 1.35
    return pd.DataFrame(values, index=features, columns=sample_ids)


def _clinical_from_samples(samples: pd.DataFrame, matrix: pd.DataFrame) -> pd.DataFrame:
    if not samples.empty and "sample_id" in samples.columns:
        clinical = samples.copy()
    else:
        clinical = pd.DataFrame({"sample_id": list(matrix.columns)})
    if "condition" not in clinical.columns:
        midpoint = max(1, clinical.shape[0] // 2)
        clinical["condition"] = ["control"] * midpoint + ["treated"] * (clinical.shape[0] - midpoint)
    if "survival_time" not in clinical.columns:
        clinical["survival_time"] = np.linspace(18, 60, clinical.shape[0]).round(1)
    if "event" not in clinical.columns:
        clinical["event"] = [idx % 2 for idx in range(clinical.shape[0])]
    if "age" not in clinical.columns:
        clinical["age"] = np.linspace(45, 70, clinical.shape[0]).round(1)
    return clinical


def _align_matrix_to_samples(matrix: pd.DataFrame, samples: pd.DataFrame) -> pd.DataFrame:
    if samples.empty or "sample_id" not in samples.columns:
        return matrix
    ordered = [sample for sample in samples["sample_id"].astype(str) if sample in matrix.columns]
    return matrix[ordered] if ordered else matrix


def _normalize_matrix(module_name: str, matrix: pd.DataFrame) -> pd.DataFrame:
    numeric = matrix.apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    if module_name == "proteomics":
        return proteomics.prepare_abundance(numeric, {})[2]
    if module_name == "methylation":
        return numeric
    if module_name != "wgcna":
        numeric = numeric.fillna(0.0)
    if module_name == "rnaseq":
        lib_sizes = numeric.sum(axis=0).replace(0, np.nan)
        cpm = numeric.divide(lib_sizes, axis=1) * 1_000_000
        return np.log2(cpm.fillna(0.0) + 1.0)
    if module_name in {"publicdb", "wgcna", "single_gene", "clinical_assoc"}:
        return np.log2(numeric.clip(lower=0) + 1.0) if (numeric.min().min() >= 0 and numeric.max().max() > 50) else numeric
    return numeric


def _differential_stats(matrix: pd.DataFrame, samples: pd.DataFrame, design: dict[str, Any], *, observed_only=False) -> pd.DataFrame:
    condition_column = str(design.get("condition_column", "condition"))
    control = str(design.get("control", "control"))
    case = str(design.get("case", "treated"))
    lookup = {}
    if condition_column in samples.columns and "sample_id" in samples.columns:
        lookup = dict(zip(samples["sample_id"].astype(str), samples[condition_column].astype(str)))
    control_cols = [col for col in matrix.columns if lookup.get(str(col), None if observed_only else control) == control]
    case_cols = [col for col in matrix.columns if lookup.get(str(col), case) == case]
    if not observed_only and (not control_cols or not case_cols):
        midpoint = max(1, matrix.shape[1] // 2)
        control_cols = list(matrix.columns[:midpoint])
        case_cols = list(matrix.columns[midpoint:])
    # Reuse the Welch t implementation so the main module flow and the
    # two-group backends agree on p-values; keep the legacy column names for
    # downstream compatibility.
    welch = _two_group_stats(matrix, control_cols, case_cols, observed_only=observed_only)
    return pd.DataFrame(
        {
            "feature_id": welch["feature_id"].to_numpy(),
            "control_mean": welch["control_mean"].to_numpy(),
            "case_mean": welch["case_mean"].to_numpy(),
            "effect_size": welch["log2FC"].to_numpy(),
            "log2FC": welch["log2FC"].to_numpy(),
            "z_score": welch["statistic"].to_numpy(),
            "df": welch["df"].to_numpy(),
            "pvalue": welch["pvalue"].to_numpy(),
            "padj": welch["padj"].to_numpy(),
            "test_method": welch["test_method"].to_numpy(),
        }
    ).sort_values(["padj", "pvalue"])


def _normal_sf(value: float) -> float:
    return 0.5 * math.erfc(float(value) / math.sqrt(2.0))


def _benjamini_hochberg(pvalues: pd.Series) -> pd.Series:
    values = pvalues.fillna(1.0).to_numpy(dtype=float)
    order = np.argsort(values)
    adjusted = np.empty_like(values)
    cumulative = 1.0
    n = len(values)
    for idx in order[::-1]:
        rank = int(np.where(order == idx)[0][0]) + 1
        cumulative = min(cumulative, values[idx] * n / rank)
        adjusted[idx] = cumulative
    return pd.Series(np.clip(adjusted, 0, 1), index=pvalues.index)


def _write_common_tables(
    module_name: str,
    matrix: pd.DataFrame,
    stats: pd.DataFrame,
    samples: pd.DataFrame,
    inputs: BulkInputs,
    tables_dir: Path,
) -> dict[str, str]:
    paths = {
        "normalized_matrix": tables_dir / "normalized_matrix.tsv",
        "differential_results": tables_dir / "differential_results.tsv",
        "top_features": tables_dir / "top_features.tsv",
        "sample_summary": tables_dir / "sample_summary.tsv",
        "method_summary": tables_dir / "method_summary.tsv",
    }
    matrix.to_csv(paths["normalized_matrix"], sep="\t")
    stats.to_csv(paths["differential_results"], sep="\t", index=False)
    stats.head(30).to_csv(paths["top_features"], sep="\t", index=False)
    samples.to_csv(paths["sample_summary"], sep="\t", index=False)
    return {key: str(path) for key, path in paths.items()}


def _write_method_summary(path, module_name, source, stats, details):
    testing = ", ".join(sorted(set(stats["test_method"].dropna()))) or "no_estimable_features"
    rows = {"module": module_name, "backend": "python", "input_source": source,
            "normalization": _normalization_label(module_name), "testing": testing}
    rows.update(details)
    pd.DataFrame(rows.items(), columns=["field", "value"]).to_csv(path, sep="\t", index=False)


def _normalization_label(module_name: str) -> str:
    return {
        "rnaseq": "log2(CPM+1)",
        "methylation": "Beta range and missingness QC; M-value transform for limma",
        "proteomics": "log2 abundance when count-scale",
        "publicdb": "expression matrix scale-preserving/log2 when count-scale",
        "wgcna": "expression matrix scale-preserving/log2 when count-scale",
        "single_gene": "expression matrix scale-preserving/log2 when count-scale",
        "clinical_assoc": "feature matrix scale-preserving/log2 when count-scale",
    }.get(module_name, "numeric matrix")


def _rnaseq_tables(matrix: pd.DataFrame, stats: pd.DataFrame, tables_dir: Path) -> dict[str, str]:
    counts_qc = tables_dir / "rnaseq_count_qc.tsv"
    enrich = tables_dir / "enrichment_ready_genes.tsv"
    pd.DataFrame(
        {
            "sample_id": matrix.columns.astype(str),
            "library_size_log2cpm_sum": matrix.sum(axis=0).to_numpy(),
            "detected_features": (matrix > 0).sum(axis=0).to_numpy(),
        }
    ).to_csv(counts_qc, sep="\t", index=False)
    stats.loc[:, ["feature_id", "log2FC", "padj"]].to_csv(enrich, sep="\t", index=False)
    return {"rnaseq_count_qc": str(counts_qc), "enrichment_ready_genes": str(enrich)}


def _matrix_to_tsv(matrix: pd.DataFrame, path: Path) -> None:
    frame = matrix.copy()
    frame.index = frame.index.astype(str)
    frame.columns = frame.columns.astype(str)
    frame.insert(0, "feature_id", frame.index)
    frame.to_csv(path, sep="\t", index=False)


def _r_engine_available(module_name: str, script: str, required_package: str) -> tuple[str, str]:
    """Return ``(status, detail)`` for an optional R analysis backend.

    ``status`` is ``ready`` only when both a usable Rscript and the required R
    package exist. Anything else is an explicit ``skipped`` reason; callers must
    never claim a limma/WGCNA result without the actual engine.
    """
    rscript = resolve_rscript(module_name)
    if rscript is None:
        return "skipped", "dependency_missing:Rscript"
    try:
        script_path = resolve_packaged_asset("scripts", "R", script)
    except FileNotFoundError:
        return "skipped", f"missing_backend_script:{script}"
    probe = subprocess.run(
        [str(rscript), "-e", f'if(!requireNamespace("{required_package}", quietly=TRUE)) quit(status=2)'],
        check=False, capture_output=True, text=True, timeout=120,
    )
    if probe.returncode != 0:
        return "skipped", f"dependency_missing:{required_package}"
    return "ready", str(script_path)


def _try_r_limma(matrix, samples, design, module_name, script, paths, options):
    status, script_path = _r_engine_available(module_name, script, "limma")
    if status != "ready":
        return {"status": "skipped", "reason": script_path}, None
    directory = paths["result"].parent
    matrix_tsv = directory / f"{module_name}_limma_input_matrix.tsv"
    samples_tsv = directory / f"{module_name}_limma_input_samples.tsv"
    _matrix_to_tsv(matrix, matrix_tsv)
    samples.to_csv(samples_tsv, sep="\t", index=False)
    command = [
        str(resolve_rscript(module_name)), script_path,
        "--matrix", str(matrix_tsv), "--samples", str(samples_tsv),
        "--output", str(paths["result"]), "--object", str(paths["rds"]),
        "--condition-column", str(design.get("condition_column", "condition")),
        "--control", str(design.get("control", "control")),
        "--case", str(design.get("case", "treated")),
        "--options", json.dumps(options), "--design-log", str(paths["design"]),
        "--exclusions", str(paths["exclusions"]), "--sensitivity", str(paths["sensitivity"]),
    ]
    try:
        completed = subprocess.run(command, check=False, capture_output=True, text=True, timeout=900)
        if completed.returncode:
            (directory / f"{module_name}_limma_engine.log").write_text(completed.stdout + completed.stderr)
            return {"status": "skipped", "reason": "r_limma_failed"}, None
        payload = json.loads(completed.stdout.strip().splitlines()[-1])
        if payload.get("status") != "ready":
            return payload, None
        result = pd.read_csv(paths["result"], sep="\t", dtype={"feature_id": str, "region_id": str, "probe_id": str})
    except (OSError, subprocess.TimeoutExpired, ValueError, IndexError) as exc:
        return {"status": "skipped", "reason": f"r_limma_failed:{type(exc).__name__}"}, None
    return payload, result


def _run_nonrna_limma(*, module_name, matrix, samples, design, tables_dir, figures_dir, objects_dir,
                      analysis_fields, options, config):
    protein = module_name == "proteomics"
    backend_id = "proteomics.de.limma_optional" if protein else "methylation.dmp.limma_beta"
    prefix = "proteomics_limma" if protein else "methylation_dmp"
    result_key = "limma_de_results" if protein else "dmp_limma_results"
    feature = "protein_id" if protein else "region_id"
    effect = "log2_abundance_delta" if protein else "m_value_delta"
    warning = ("蛋白差异基于丰度统计。共丰度相关不能写成真实物理互作。"
               if protein else f"DMP 不是完整 DMR。{methylation.DMR_WARNING}")
    paths = _backend_paths(tables_dir, figures_dir, objects_dir, prefix=prefix, result_name=result_key)
    design_key, exclusion_key = f"{module_name}_design_covariates", f"{module_name}_model_exclusions"
    paths.update(rds=objects_dir / f"{prefix}_backend.rds", design=tables_dir / f"{design_key}.tsv",
                 exclusions=tables_dir / f"{exclusion_key}.tsv",
                 sensitivity=tables_dir / "proteomics_imputation_sensitivity.tsv")
    group = _validated_two_group_columns(matrix, samples, design, min_per_group=2)
    if group["status"] != "ready":
        return _write_bulk_backend_skip(paths, backend_id, analysis_fields, group["reason"], warning)

    model = {key: options.get(key, design.get(key)) for key in ("covariates", "batch_column", "block_column")}
    if not protein:
        model["block_column"] = None
    model["imputation"] = options.get("imputation", "none") if protein else "none"
    if protein:
        model.update(
            min_valid_fraction_per_group=float(options.get("min_valid_fraction_per_group", 0.5)),
            imputation_seed=int(options.get("imputation_seed", 7)),
            minprob_shift=float(options.get("minprob_shift", 1.8)),
            minprob_width=float(options.get("minprob_width", 0.3)),
        )
        if (model["imputation"] not in {"none", "minprob", "knn"}
                or not 0 <= model["min_valid_fraction_per_group"] <= 1
                or not 0 <= model["imputation_seed"] <= 2**31 - 1
                or not np.isfinite(model["minprob_width"]) or model["minprob_width"] <= 0
                or not np.isfinite(model["minprob_shift"]) or model["minprob_shift"] < 0):
            return _write_bulk_backend_skip(paths, backend_id, analysis_fields, "invalid_proteomics_model_configuration", warning)

    script = "proteomics_limma_backend.R" if protein else "methylation_dmp_limma.R"
    payload, result = _try_r_limma(matrix, samples, design, module_name, script, paths, model)
    reason = payload.get("reason", "")
    high_level = analysis_fields.get("analysis_level") == "production_backend"
    test_matrix = matrix if protein else methylation.m_values(matrix)
    table_artifacts = {key: str(paths[name]) for key, name in [(design_key, "design"), (exclusion_key, "exclusions")]
                       if paths[name].is_file()}
    if result is None:
        can_preview = (reason in {"dependency_missing:Rscript", "dependency_missing:limma"} and not high_level
                       and not any(model[k] for k in ("batch_column", "block_column", "covariates"))
                       and model["imputation"] == "none")
        if not can_preview:
            outcome = _write_bulk_backend_skip(paths, backend_id, analysis_fields, reason or "r_limma_not_ready", warning)
            outcome["artifacts"]["tables"].update(table_artifacts)
            return outcome
        control, case = group["control_cols"], group["case_cols"]
        valid_control, valid_case = matrix[control].count(axis=1), matrix[case].count(axis=1)
        fraction = model.get("min_valid_fraction_per_group", 0)
        keep = valid_control.ge(max(2, math.ceil(len(control) * fraction))) & valid_case.ge(max(2, math.ceil(len(case) * fraction)))
        if not keep.any():
            return _write_bulk_backend_skip(paths, backend_id, analysis_fields, "no_estimable_features", warning)
        result = _two_group_stats(test_matrix.loc[keep], control, case, observed_only=True)
        result = result.rename(columns={"feature_id": feature, "log2FC": effect, "pvalue": "P.Value", "statistic": "t"})
        result["logFC"] = result[effect]
        result["AveExpr"] = result[feature].map(test_matrix.mean(axis=1))
        result["n_valid_control"] = result[feature].map(valid_control)
        result["n_valid_case"] = result[feature].map(valid_case)
        if protein:
            result["log2FC"] = result[effect]
            result["imputed_fraction"] = 0.0
        else:
            result["mean_beta_control"] = result[feature].map(matrix[control].mean(axis=1))
            result["mean_beta_case"] = result[feature].map(matrix[case].mean(axis=1))
            result["beta_delta"] = result["mean_beta_case"] - result["mean_beta_control"]
        result["method"] = f"welch_t_python_fallback_not_limma_not_for_production:{reason}"
    elif protein:
        result["protein_id"] = result["feature_id"].astype(str)
        result[effect] = result["logFC"]
    result = result.sort_values(["padj", "P.Value"], na_position="last")
    result.insert(0, "backend_id", backend_id)
    result["method_boundary"] = warning
    result["control_group"] = group["control"]
    result["case_group"] = group["case"]
    figure_artifacts = {f"{prefix}_volcano": str(paths["volcano"]), f"{prefix}_heatmap": str(paths["heatmap"])}
    if protein:
        figure_artifacts["proteomics_ma_plot"] = proteomics.write_ma_plot(result, figures_dir)
        if model["imputation"] != "none" and paths["sensitivity"].is_file():
            proteomics.finish_sensitivity(paths["sensitivity"])
            table_artifacts["proteomics_imputation_sensitivity"] = str(paths["sensitivity"])
    else:
        result, extra_tables, extra_figures = methylation.methylation_context(result, options, config, tables_dir, figures_dir)
        table_artifacts.update(extra_tables)
        table_artifacts["annotation_ready_dmp"] = write_table(result, tables_dir, "annotation_ready_dmp")
        figure_artifacts.update(extra_figures)
    result.to_csv(paths["result"], sep="\t", index=False)
    _write_backend_status(paths["status"], backend_id, "ready", "", analysis_fields, warning, group)
    _write_backend_versions(paths["versions"], backend_id, payload.get("limma_version", "not_run_or_unreported"))
    used_paths = {key: path for key, path in paths.items() if path.is_file() or key in {"volcano", "heatmap", "object", "manifest"}}
    _write_backend_manifest(paths["manifest"], backend_id, "ready", "", analysis_fields, warning, used_paths, group)
    _write_bulk_backend_object(paths["object"], backend_id, "ready", result.head(100), warning)
    _write_backend_volcano(result.assign(log2FC=result[effect]), paths["volcano"], title=f"{module_name.capitalize()} differential test")
    _write_backend_heatmap(test_matrix, group["control_cols"] + group["case_cols"],
                           result[feature].astype(str).head(40).tolist(), paths["heatmap"], title=f"{module_name.capitalize()} differential features")
    objects = {f"{prefix}_backend_object": str(paths["object"])}
    if paths["rds"].is_file():
        objects[f"{prefix}_backend_rds"] = str(paths["rds"])
    table_artifacts.update({result_key: str(paths["result"]), f"{prefix}_backend_status": str(paths["status"]),
                            f"{prefix}_backend_manifest": str(paths["manifest"]), f"{prefix}_backend_versions": str(paths["versions"])})
    methods = {
        "backend": "R limma" if payload.get("status") == "ready" else "Python Welch preview",
        "testing": result["method"].iloc[0], "ebayes_mode": payload.get("ebayes_mode", "not_applied"),
        "imputation": payload.get("imputation", "none"),
        "batch_column": model["batch_column"] or "", "covariates": json.dumps(model["covariates"] or []),
        "block_column": model["block_column"] or "", "block_correlation": payload.get("block_correlation"),
    }
    return {
        "backend_id": backend_id, "status": "ready", "analysis_level": analysis_fields["analysis_level"],
        "skip_reason": "", "interpretation_warning": warning, "methods": methods,
        "artifacts": {"tables": table_artifacts, "figures": figure_artifacts, "objects": objects},
    }


def _backend_paths(tables_dir: Path, figures_dir: Path, objects_dir: Path, *, prefix: str, result_name: str) -> dict[str, Path]:
    return {
        "result": tables_dir / f"{result_name}.tsv",
        "status": tables_dir / f"{prefix}_backend_status.tsv",
        "manifest": tables_dir / f"{prefix}_backend_manifest.json",
        "versions": tables_dir / f"{prefix}_backend_versions.tsv",
        "volcano": figures_dir / f"{prefix}_volcano.png",
        "heatmap": figures_dir / f"{prefix}_heatmap.png",
        "object": objects_dir / f"{prefix}_backend.json",
    }


def _validated_two_group_columns(matrix: pd.DataFrame, samples: pd.DataFrame, design: dict[str, Any], *, min_per_group: int) -> dict[str, Any]:
    condition_column = str(design.get("condition_column", "condition"))
    control = str(design.get("control", "control"))
    case = str(design.get("case", "treated"))
    if samples.empty or "sample_id" not in samples.columns:
        return {"status": "skipped", "reason": "missing_samplesheet_with_sample_id", "control": control, "case": case, "control_cols": [], "case_cols": []}
    if condition_column not in samples.columns:
        return {"status": "skipped", "reason": f"missing_condition_column:{condition_column}", "control": control, "case": case, "control_cols": [], "case_cols": []}
    if samples["sample_id"].astype(str).duplicated().any():
        return {"status": "skipped", "reason": "duplicate_sample_id", "control": control,
                "case": case, "control_cols": [], "case_cols": []}
    lookup = dict(zip(samples["sample_id"].astype(str), samples[condition_column].astype(str)))
    control_cols = [col for col in matrix.columns.astype(str) if lookup.get(str(col)) == control]
    case_cols = [col for col in matrix.columns.astype(str) if lookup.get(str(col)) == case]
    if len(control_cols) < min_per_group or len(case_cols) < min_per_group:
        return {
            "status": "skipped",
            "reason": f"insufficient_replicates:control={len(control_cols)};case={len(case_cols)};required={min_per_group}",
            "control": control,
            "case": case,
            "control_cols": control_cols,
            "case_cols": case_cols,
        }
    return {"status": "ready", "reason": "", "control": control, "case": case, "control_cols": control_cols, "case_cols": case_cols}


def _two_group_stats(matrix: pd.DataFrame, control_cols: list[str], case_cols: list[str], *, observed_only=False) -> pd.DataFrame:
    """Welch two-sample t-test with per-feature df and BH FDR.

    Small cohorts with unequal variance are where a normal z approximation
    inflates significance. We use scipy's Welch t when available and record the
    test explicitly. If scipy is absent we fall back to the legacy normal
    approximation and mark every row
    ``normal_approx_fallback_not_for_production`` so a fallback can never be
    mistaken for a validated result.
    """
    control = matrix[control_cols].apply(pd.to_numeric, errors="coerce")
    case = matrix[case_cols].apply(pd.to_numeric, errors="coerce")
    control_mean = control.mean(axis=1)
    case_mean = case.mean(axis=1)
    effect = case_mean - control_mean
    if observed_only:
        from scipy.stats import t as t_distribution

        n_ctrl, n_case = control.count(axis=1), case.count(axis=1)
        ctrl_se = control.var(axis=1, ddof=1) / n_ctrl
        case_se = case.var(axis=1, ddof=1) / n_case
        se2 = (ctrl_se + case_se).where(n_ctrl.ge(2) & n_case.ge(2)).replace(0, np.nan)
        df = se2.pow(2) / (ctrl_se.pow(2) / (n_ctrl - 1) + case_se.pow(2) / (n_case - 1))
        statistic = effect / np.sqrt(se2)
        pvalue = pd.Series(2 * t_distribution.sf(statistic.abs(), df), index=matrix.index)
        return pd.DataFrame({
            "feature_id": matrix.index.astype(str), "control_mean": control_mean, "case_mean": case_mean,
            "log2FC": effect, "statistic": statistic, "df": df, "pvalue": pvalue, "padj": observed_fdr(pvalue),
            "test_method": np.where(pvalue.notna(), "welch_t_observed", "not_estimable"),
        }).sort_values(["padj", "pvalue"]).reset_index(drop=True)
    control_var = control.var(axis=1, ddof=1).fillna(0.0)
    case_var = case.var(axis=1, ddof=1).fillna(0.0)
    n_ctrl, n_case = max(1, len(control_cols)), max(1, len(case_cols))
    se2 = (control_var / n_ctrl) + (case_var / n_case)

    scipy_available = importlib.util.find_spec("scipy") is not None
    if scipy_available:
        from scipy import stats as scipy_stats

        # scipy can return NaN for constant features; replace those with a
        # p-value of 1 so BH FDR stays well defined.
        with np.errstate(invalid="ignore", divide="ignore"):
            tstat, pvals = scipy_stats.ttest_ind(
                case.to_numpy(dtype=float), control.to_numpy(dtype=float),
                axis=1, equal_var=False,
            )
        tstat = pd.Series(tstat, index=matrix.index).replace([np.inf, -np.inf], np.nan).fillna(0.0)
        pvalue = pd.Series(pvals, index=matrix.index).fillna(1.0).clip(0, 1)
        # Welch-Satterthwaite degrees of freedom, recorded explicitly.
        df_values = (se2 ** 2) / (
            ((control_var / n_ctrl) ** 2 / max(1, n_ctrl - 1)) +
            ((case_var / n_case) ** 2 / max(1, n_case - 1))
        ).replace(0, np.nan)
        df_values = df_values.replace([np.inf, -np.inf], np.nan).fillna(max(1, n_ctrl + n_case - 2))
        test_method = "welch_t_scipy"
    else:
        stderr = np.sqrt(se2).replace(0, np.nan).fillna(matrix.std(axis=1).replace(0, np.nan).fillna(1.0))
        tstat = (effect / stderr).fillna(0.0)
        pvalue = pd.Series([_normal_sf(abs(value)) * 2 for value in tstat], index=matrix.index)
        df_values = pd.Series(max(1, n_ctrl + n_case - 2), index=matrix.index, dtype=float)
        test_method = "normal_approx_fallback_not_for_production"

    padj = _benjamini_hochberg(pvalue)
    return pd.DataFrame(
        {
            "feature_id": matrix.index.astype(str),
            "control_mean": control_mean.to_numpy(),
            "case_mean": case_mean.to_numpy(),
            "log2FC": effect.to_numpy(),
            "statistic": tstat.to_numpy(),
            "df": df_values.to_numpy(),
            "pvalue": pvalue.to_numpy(),
            "padj": padj.to_numpy(),
            "test_method": test_method,
        }
    ).sort_values(["padj", "pvalue"])


def _write_bulk_backend_skip(paths: dict[str, Path], backend_id: str, analysis_fields: dict[str, Any], reason: str, warning: str) -> dict[str, Any]:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": "skipped",
                "reason": reason,
                "method_boundary": warning,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
            }
        ]
    ).to_csv(paths["result"], sep="\t", index=False)
    _write_backend_status(paths["status"], backend_id, "skipped", reason, analysis_fields, warning, {})
    _write_backend_versions(paths["versions"], backend_id)
    _write_backend_manifest(paths["manifest"], backend_id, "skipped", reason, analysis_fields, warning,
                            {key: path for key, path in paths.items() if key not in {"rds", "sensitivity", "design", "exclusions"}}, {})
    _write_bulk_backend_object(paths["object"], backend_id, "skipped", pd.DataFrame(), warning)
    _write_placeholder_backend_figure(paths["volcano"], title=backend_id, message=reason)
    _write_placeholder_backend_figure(paths["heatmap"], title=backend_id, message=reason)
    return {
        "backend_id": backend_id,
        "status": "skipped",
        "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
        "skip_reason": reason,
        "interpretation_warning": warning,
        "artifacts": {
            "tables": {
                "result": str(paths["result"]),
                "backend_status": str(paths["status"]),
                "backend_manifest": str(paths["manifest"]),
                "backend_versions": str(paths["versions"]),
            },
            "figures": {"volcano": str(paths["volcano"]), "heatmap": str(paths["heatmap"])},
            "objects": {"backend_object": str(paths["object"])},
        },
    }


def _write_backend_status(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], warning: str, group: dict[str, Any]) -> None:
    pd.DataFrame(
        [
            {
                "backend_id": backend_id,
                "status": status,
                "reason": reason,
                "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
                "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
                "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
                "control_group": group.get("control", ""),
                "case_group": group.get("case", ""),
                "n_control": len(group.get("control_cols", []) or []),
                "n_case": len(group.get("case_cols", []) or []),
                "method_boundary": warning,
            }
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_backend_versions(path: Path, backend_id: str, limma_version: str = "not_run") -> None:
    pd.DataFrame(
        [
            {"backend_id": backend_id, "tool": "python", "version": "runtime"},
            {"backend_id": backend_id, "tool": "numpy", "version": np.__version__},
            {"backend_id": backend_id, "tool": "pandas", "version": pd.__version__},
            {"backend_id": backend_id, "tool": "Rscript", "version": "available" if shutil.which("Rscript") else "not_available"},
            {"backend_id": backend_id, "tool": "limma", "version": limma_version},
        ]
    ).to_csv(path, sep="\t", index=False)


def _write_backend_manifest(path: Path, backend_id: str, status: str, reason: str, analysis_fields: dict[str, Any], warning: str, paths: dict[str, Path], group: dict[str, Any]) -> None:
    manifest = {
        "backend_id": backend_id,
        "status": status,
        "skip_reason": reason,
        "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
        "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and status == "ready"),
        "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and status == "ready"),
        "method_boundary": warning,
        "group_design": {key: value for key, value in group.items() if key in {"control", "case", "control_cols", "case_cols", "reason"}},
        "artifacts": {key: str(value) for key, value in paths.items()},
        "generated_at": datetime.now(timezone.utc).isoformat(),
    }
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")


def _write_bulk_backend_object(path: Path, backend_id: str, status: str, frame: pd.DataFrame, warning: str) -> None:
    payload = {
        "backend_id": backend_id,
        "status": status,
        "method_boundary": warning,
        "top_rows": frame.to_dict(orient="records") if not frame.empty else [],
    }
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")


def _write_backend_volcano(stats: pd.DataFrame, path: Path, *, title: str) -> None:
    tokens = apply_clinical_journal_style()
    plot = stats.copy()
    plot["neg_log10_padj"] = -np.log10(plot["padj"].astype(float).clip(lower=1e-300))
    plt.figure(figsize=(6.4, 5.0))
    plt.scatter(plot["log2FC"].astype(float), plot["neg_log10_padj"], s=14, alpha=0.65, color=tokens["primary"])
    plt.axhline(-np.log10(0.05), color=tokens["muted"], lw=0.9, ls="--")
    plt.axvline(0, color=tokens["muted"], lw=0.9)
    plt.xlabel("Effect size")
    plt.ylabel("-log10 adjusted P")
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_backend_heatmap(matrix: pd.DataFrame, columns: list[str], features: list[str], path: Path, *, title: str) -> None:
    tokens = apply_clinical_journal_style()
    selected_features = [feature for feature in features if feature in matrix.index][: min(40, len(features))]
    selected_columns = [column for column in columns if column in matrix.columns]
    if not selected_features or not selected_columns:
        _write_placeholder_backend_figure(path, title=title, message="No features available")
        return
    heat = matrix.loc[selected_features, selected_columns].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    heat = heat.sub(heat.mean(axis=1), axis=0).div(heat.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    plt.figure(figsize=(7.2, max(4.5, min(9.0, 0.18 * len(selected_features) + 2.0))))
    sns.heatmap(heat, cmap="vlag", center=0, cbar_kws={"label": "row z-score"})
    plt.xlabel("Sample")
    plt.ylabel("Feature")
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_placeholder_backend_figure(path: Path, *, title: str, message: str) -> None:
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(5.8, 3.6))
    plt.text(0.5, 0.5, message, ha="center", va="center", wrap=True, color=tokens["muted"])
    plt.axis("off")
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _bulk_backend_execution_row(result: dict[str, Any], analysis_fields: dict[str, Any]) -> dict[str, Any]:
    ready = result.get("status") == "ready"
    return {
        "backend_id": result.get("backend_id", ""),
        "status": "ready" if ready else "skipped",
        "analysis_level": analysis_fields.get("analysis_level") or "smoke_backend",
        "delivery_allowed": bool(analysis_fields.get("delivery_allowed") is True and ready),
        "validation_evidence_allowed": bool(analysis_fields.get("validation_evidence_allowed") is True and ready),
        "reason": "" if ready else str(result.get("skip_reason") or "backend_not_ready"),
        "backend_slurm_job_id": "",
        "interpretation_warning": str(result.get("interpretation_warning") or result.get("method_boundary") or ""),
    }


def _merge_backend_artifacts(artifacts: dict[str, dict[str, str]], backend_artifacts: dict[str, Any]) -> None:
    for section in ("tables", "figures", "objects"):
        values = backend_artifacts.get(section) if isinstance(backend_artifacts, dict) else None
        if isinstance(values, dict):
            artifacts.setdefault(section, {}).update({str(key): str(value) for key, value in values.items()})


def _wgcna_tables(matrix: pd.DataFrame, clinical: pd.DataFrame, tables_dir: Path) -> dict[str, str]:
    result = run_wgcna(matrix, clinical, tables_dir, tables_dir, tables_dir, {}, {}, {})
    return {**result["artifacts"]["tables"], "wgcna_status": result["status"],
            "wgcna_skip_reason": result["skip_reason"]}


def _clinical_assoc_tables(matrix: pd.DataFrame, clinical: pd.DataFrame, tables_dir: Path) -> dict[str, str]:
    assoc = tables_dir / "clinical_feature_associations.tsv"
    feature_associations(matrix, clinical).to_csv(assoc, sep="\t", index=False)
    return {"clinical_feature_associations": str(assoc)}


def _numeric_clinical_by_sample(clinical: pd.DataFrame) -> pd.DataFrame:
    """Numeric clinical columns indexed by ``sample_id``.

    Falls back to a positional index only when the table carries no sample
    identifier, which the upstream contract normally guarantees.
    """
    numeric = clinical.select_dtypes(include=[np.number])
    if "sample_id" in clinical.columns:
        frame = numeric.copy()
        frame.index = clinical["sample_id"].astype(str).to_numpy()
        # A duplicated id would make reindex raise; keep the first record.
        return frame[~frame.index.duplicated(keep="first")]
    return numeric


def _run_local_enrichment(
    *,
    config: dict[str, Any],
    module_name: str,
    de_table_path: Path,
    output_dir: Path,
    analysis_level: str,
) -> dict[str, Any]:
    """Local-GMT enrichment after the DE table exists; skips when no GMT."""
    from ultimate.enrichment_backend import run_enrichment

    if not de_table_path.is_file():
        return {"status": "skipped", "reason": "missing_de_table", "artifacts": {}}
    try:
        de_table = pd.read_csv(de_table_path, sep="\t")
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError):
        return {"status": "skipped", "reason": "unreadable_de_table", "artifacts": {}}
    return run_enrichment(
        de_table=de_table,
        config=config,
        module_name=module_name,
        output_dir=output_dir,
        analysis_level=analysis_level,
    )


def _write_common_figures(
    module_name: str,
    matrix: pd.DataFrame,
    stats: pd.DataFrame,
    samples: pd.DataFrame,
    figures_dir: Path,
    design: dict[str, Any],
) -> dict[str, str]:
    pca = figures_dir / "pca.png"
    volcano = figures_dir / "volcano.png"
    heatmap = figures_dir / "top_feature_heatmap.png"
    _plot_pca(matrix, samples, design, pca, title=f"{module_name} PCA")
    _plot_volcano(stats, volcano, title=f"{module_name} Volcano")
    top = [feature for feature in stats.head(15)["feature_id"] if feature in matrix.index]
    _plot_heatmap(matrix.loc[top], heatmap, title=f"{module_name} Top features")
    return {"pca": str(pca), "volcano": str(volcano), "heatmap": str(heatmap)}


def _write_module_figures(
    module_name: str,
    matrix: pd.DataFrame,
    stats: pd.DataFrame,
    samples: pd.DataFrame,
    inputs: BulkInputs,
    figures_dir: Path,
    module_cfg: dict[str, Any],
    clinical: pd.DataFrame | None = None,
) -> dict[str, str]:
    paths: dict[str, str] = {}
    if module_name in {"proteomics", "wgcna", "clinical_assoc"}:
        path = figures_dir / "correlation_network_proxy.png"
        _plot_correlation(matrix, path, title=f"{module_name} correlation")
        paths["correlation_network_proxy"] = str(path)
    return paths


def _plot_pca(matrix: pd.DataFrame, samples: pd.DataFrame, design: dict[str, Any], path: Path, title: str) -> None:
    tokens = apply_clinical_journal_style()
    plot_matrix = matrix.dropna(how="all")
    plot_matrix = plot_matrix.T.fillna(plot_matrix.median(axis=1)).T
    values = plot_matrix.T.to_numpy(dtype=float)
    if not values.size:
        _write_placeholder_backend_figure(path, title=title, message="No observed features for PCA")
        return
    values = values - values.mean(axis=0, keepdims=True)
    _, _, vt = np.linalg.svd(values, full_matrices=False)
    coords = values @ vt[:2].T if vt.shape[0] >= 2 else np.c_[values[:, 0], np.zeros(values.shape[0])]
    condition_column = str(design.get("condition_column", "condition"))
    condition = ["sample"] * len(matrix.columns)
    if condition_column in samples.columns and "sample_id" in samples.columns:
        lookup = dict(zip(samples["sample_id"].astype(str), samples[condition_column].astype(str)))
        condition = [lookup.get(str(col), "sample") for col in matrix.columns]
    plt.figure(figsize=(6, 4))
    sns.scatterplot(x=coords[:, 0], y=coords[:, 1], hue=condition, s=80, edgecolor="white", linewidth=0.4)
    for x, y, label in zip(coords[:, 0], coords[:, 1], matrix.columns):
        plt.text(x, y, str(label), fontsize=8)
    plt.title(title)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _plot_volcano(stats: pd.DataFrame, path: Path, title: str) -> None:
    tokens = apply_clinical_journal_style()
    frame = stats.copy()
    frame["neg_log10_padj"] = -np.log10(frame["padj"].clip(lower=1e-12))
    frame["class"] = np.where(frame["padj"] < 0.1, np.where(frame["effect_size"] > 0, "Up", "Down"), "NS")
    palette = {"Up": tokens["case"], "Down": tokens["control"], "NS": tokens["neutral"]}
    plt.figure(figsize=(6, 4))
    sns.scatterplot(data=frame, x="effect_size", y="neg_log10_padj", hue="class", palette=palette, s=20, linewidth=0, alpha=0.85)
    plt.axvline(1, color=tokens["muted"], linestyle="--", linewidth=0.8)
    plt.axvline(-1, color=tokens["muted"], linestyle="--", linewidth=0.8)
    plt.title(title)
    plt.xlabel("Effect size")
    plt.ylabel("-log10(FDR)")
    plt.tight_layout()
    save_figure(path, style=tokens)


def _plot_heatmap(matrix: pd.DataFrame, path: Path, title: str) -> None:
    if matrix.empty or not matrix.notna().any().any():
        _write_placeholder_backend_figure(path, title=title, message="No observed features to plot")
        return
    tokens = apply_clinical_journal_style()
    plt.figure(figsize=(7, 5))
    sns.heatmap(matrix, cmap=continuous_cmap(tokens), yticklabels=True, cbar_kws={"label": "Value"})
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _plot_correlation(matrix: pd.DataFrame, path: Path, title: str) -> None:
    tokens = apply_clinical_journal_style()
    corr = matrix.iloc[:20].T.corr()
    if corr.empty or not corr.notna().any().any():
        _write_placeholder_backend_figure(path, title=title, message="No estimable correlations")
        return
    plt.figure(figsize=(5.5, 4.8))
    sns.heatmap(corr, cmap=continuous_cmap(tokens), center=0)
    plt.title(title)
    plt.tight_layout()
    save_figure(path, style=tokens)


def _write_bulk_objects(module_name: str, matrix: pd.DataFrame, stats: pd.DataFrame, inputs: BulkInputs, objects_dir: Path) -> dict[str, str]:
    manifest = {
        "module": module_name,
        "backend": "python",
        "matrix_shape": list(matrix.shape),
        "input_source": inputs.source,
        "top_features": stats.head(15)["feature_id"].tolist(),
    }
    json_path = objects_dir / "object_manifest.json"
    python_object_path = objects_dir / f"{module_name}_python_object.json"
    workspace_path = objects_dir / f"{module_name}_workspace_summary.json"
    json_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    python_object_path.write_text(json.dumps(manifest, ensure_ascii=False), encoding="utf-8")
    workspace_path.write_text(json.dumps(manifest, ensure_ascii=False), encoding="utf-8")
    return {"manifest": str(json_path), "python_object": str(python_object_path), "workspace_summary": str(workspace_path)}


def _write_backend_samplesheet(samples: pd.DataFrame, tables_dir: Path) -> Path:
    path = tables_dir / "rnaseq_de_backend_samplesheet.tsv"
    samples.to_csv(path, sep="\t", index=False)
    return path


def _rnaseq_counts_path(module_cfg: dict[str, Any], inputs: BulkInputs) -> Path | None:
    de_cfg = module_cfg.get("de_backend") if isinstance(module_cfg.get("de_backend"), dict) else {}
    candidates = (
        de_cfg.get("counts_path"),
        module_cfg.get("input_matrix"),
        module_cfg.get("matrix_path"),
        (module_cfg.get("raw") or {}).get("matrix_path") if isinstance(module_cfg.get("raw"), dict) else None,
        inputs.source if inputs.source != "demo_generated_matrix" else None,
    )
    for candidate in candidates:
        if not candidate:
            continue
        path = Path(str(candidate))
        if path.exists():
            return path
    return None


def _safe_corr(left: np.ndarray, right: np.ndarray) -> float:
    if len(left) != len(right) or np.nanstd(left) == 0 or np.nanstd(right) == 0:
        return 0.0
    return float(np.corrcoef(left, right)[0, 1])
