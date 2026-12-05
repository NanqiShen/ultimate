"""Exercise approved internal scRNA downstream orders through the public CLI."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml

from xielab_order_rehearsal import verify_report
from ultimate.scrna_smoke import _run_functional_backend, _run_liana_backend


def check_downstream(run: Path, *, require_celltypist: bool = False) -> None:
    tables = run / "results/tables"
    communication = pd.read_table(tables / "communication_backend_status.tsv").iloc[0]
    functional = pd.read_table(tables / "functional_backend_status.tsv").iloc[0]
    assert communication.status == "ready" and communication.resource == "consensus", communication
    assert functional.status == "ready" and functional.n_pathways == 14 and functional.n_tfs > 100, functional
    assert functional.progeny_prior_source == "runtime_cache" and functional.collectri_prior_source == "runtime_cache", functional
    assert functional.n_expression_genes > 1000 and communication.n_expression_genes > 1000
    for table, column, method in (
        ("liana_interactions", "magnitude_rank", {"liana_rank_aggregate_consensus"}),
        ("pathway_activity", "p_adj", {"decoupler_mlm_progeny", "decoupler_ulm_progeny"}),
        ("tf_activity", "p_adj", {"decoupler_ulm_collectri"}),
    ):
        rows = pd.read_table(tables / f"{table}.tsv")
        assert not rows.empty and set(rows.method) <= method and rows[column].notna().all(), table
        print(rows.head(5).to_json(orient="records", force_ascii=False))
    if require_celltypist:
        manifest = json.loads((run / "run_manifest.json").read_text())
        backends = manifest.get("backend_status") if "modules" not in manifest else manifest["modules"][0]["backend_execution_rows"]
        ready = {row["backend_id"] for row in backends if row["status"] == "ready"}
        assert {"scrna.annotation.celltypist", "scrna.integration.harmony"} <= ready
    for name in ("communication_network_heatmap", "pathway_activity_heatmap", "tf_activity_heatmap"):
        assert (run / "results/figures" / f"{name}.png").stat().st_size > 0


def run_negative_checks(out: Path) -> None:
    import anndata as ad
    import numpy as np

    matrix = ad.AnnData(np.arange(96, dtype=float).reshape(16, 6),
                        obs=pd.DataFrame({"cluster": ["a"] * 8 + ["b"] * 8}, index=[str(i) for i in range(16)]))
    for scenario in ("remote_prior", "missing_prior", "no_annotation", "small_groups", "low_ligand_receptor_overlap"):
        root = out / scenario
        tables = root / "tables"
        figures = root / "figures"
        tables.mkdir(parents=True)
        figures.mkdir()
        kwargs = dict(adata=matrix, tables=tables, figures=figures, analysis_level="smoke_backend")
        if scenario in {"remote_prior", "missing_prior"}:
            value = "https://example.invalid/progeny.tsv" if scenario == "remote_prior" else str(root / "missing.tsv")
            status, _ = _run_functional_backend(**kwargs, config={"resources": {"progeny": value, "collectri": str(root / "missing.tsv")}})
            expected = ("blocked", "remote_url_not_allowed") if scenario == "remote_prior" else ("skipped", "missing_local_prior")
        else:
            if scenario == "small_groups":
                matrix.obs["cell_type"] = matrix.obs["cluster"].astype(str)
            if scenario == "low_ligand_receptor_overlap":
                kwargs["adata"] = ad.AnnData(
                    np.ones((24, 6)),
                    obs=pd.DataFrame({"cell_type": ["a"] * 12 + ["b"] * 12}, index=[str(i) for i in range(24)]),
                )
            status, _ = _run_liana_backend(**kwargs, random_seed=7)
            expected = ("skipped", {
                "no_annotation": "annotation_required",
                "small_groups": "insufficient_cells_per_group",
                "low_ligand_receptor_overlap": "insufficient_gene_overlap",
            }[scenario])
        assert status["status"] == expected[0] and expected[1] in status["reason"], status
        print(scenario, status)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", choices=("pbmc", "cell_lines", "negative"), required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if args.case == "negative":
        run_negative_checks(out)
        return

    runtime = Path(os.environ["ULTIMATE_RUNTIME_ROOT"])
    checkout = Path(__file__).resolve().parents[1]
    pbmc = args.case == "pbmc"
    dataset = runtime / "cache/public_data" / ("scrna/healthy_pbmc_10x.h5ad" if pbmc else "sc_mixology/fixture_v1/sc_mixology_10x.h5ad")
    sample_ids = ("pbmc3k", "pbmc4k") if pbmc else ("scMixology",)
    module = {
        "enabled": True, "preset": "publication" if pbmc else "communication",
        "analysis_level": "production_backend", "input_h5ad": str(dataset),
        "max_cells": 2300 if pbmc else 240, "public_dataset": True,
        "raw": {"enabled": False, "input_type": "h5ad"},
    }
    if pbmc:
        module.update(batch_correction="harmony", celltypist_model=str(runtime / "cache/public_data/scrna/Immune_All_Low.pkl"))
    job_id = f"scrna_{args.case}"
    source_config = out / "project.yaml"
    source_config.write_text(yaml.safe_dump({
        "project": {"name": f"内部演练 {job_id}", "organism": "human"},
        "samples": {"items": [{"sample_id": sample, "condition": "benchmark", "input_path": str(dataset)} for sample in sample_ids]},
        "modules": {"scrna": module},
        "report": {"embed_images": True},
    }, allow_unicode=True))
    request = out / "analysis_request.yaml"
    request.write_text(yaml.safe_dump({"scope": "internal_rehearsal", "dataset": dataset.name}))

    def cli(name, *command):
        with (out / f"{name}.json").open("w") as log, (out / f"{name}.err").open("w") as errors:
            subprocess.run([sys.executable, "-m", "ultimate.cli", *map(str, command)],
                           check=True, stdout=log, stderr=errors)
        return json.loads((out / f"{name}.json").read_text())

    cli("intake", "prepare-intake", "--root", checkout, "--output-dir", out / "intake")
    job = cli("prepare", "prepare-job", "--root", out, "--job-id", job_id,
              "--config", source_config, "--analysis-request", request)
    config = Path(job["config_path"])
    run = Path(job["directories"]["runs"]) / job_id
    preflight = cli("preflight", "preflight", "--config", config)
    assert preflight["status"].startswith("ready"), preflight["status"]
    Path(job["approval_template"]).write_text(json.dumps({
        "approved": True, "approved_by": "internal-order-rehearsal",
        "approved_at": datetime.now(timezone.utc).isoformat(), "project_id": job_id,
        "input_path": str(config), "output_dir": str(run), "delivery_scope": "internal_rehearsal",
        "reason": "公开非患者基准内部演练",
    }, ensure_ascii=False))
    cli("run", "run", "--config", config, "--threads", os.environ["SLURM_CPUS_PER_TASK"])
    check_downstream(run, require_celltypist=pbmc)
    package = Path(job["directories"]["deliverables"]) / "customer"
    cli("package", "customer-package", "--run-dir", run)
    verify_report(run / "reports/report.html")
    verify_report(package / "report.html")
    for key in ("liana_interactions", "communication_network", "pathway_activity", "tf_activity"):
        assert f"Top 10：{key}" in (package / "report.html").read_text()
    delivery = cli("delivery", "delivery-check", "--run-dir", run)
    assert delivery["delivery_allowed"]
    repro = cli("repro", "export-repro", "--run-dir", run)
    checksums = pd.read_table(repro["input_checksums"]).set_index("key")
    for key in ("runtime_cache.progeny", "runtime_cache.collectri"):
        assert checksums.loc[key, "checksum_status"] == "hashed"
    subprocess.run(["bash", "-n", repro["rerun_script"]], check=True)
    print("delivery checks", delivery["summary"])


if __name__ == "__main__":
    main()
