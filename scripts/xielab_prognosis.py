#!/usr/bin/env python3
"""Run and verify offline prognosis through Ultimate's public CLI."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from prepare_xielab_prognosis_fixture import HORIZONS, TARGET, generate
from xielab_multiomics_real import verify_customer_package
from xielab_order_rehearsal import verify_report


def cli(out, step, *arguments, expected=0):
    with (out / f"{step}.json").open("w") as log, (out / f"{step}.err").open("w") as errors:
        process = subprocess.run([sys.executable, "-m", "ultimate.cli", *map(str, arguments)], stdout=log, stderr=errors)
    if process.returncode != expected:
        raise RuntimeError((step, process.returncode, (out / f"{step}.err").read_text()[-4000:]))
    return json.loads((out / f"{step}.json").read_text()) if not expected else None


def config_for(out, module, fixture, *, production=False):
    cohort = fixture["cohorts"][0]
    clinical = pd.read_table(cohort["clinical"])
    options = dict(enabled=True, analysis_level="production_backend" if production else "smoke_backend",
                   covariates=["age", "stage", "treatment"], reference_levels={"stage": "early", "treatment": "control"},
                   subgroup_variables=["stage", "treatment"], time_horizons=HORIZONS, raw={"enabled": False})
    if module == "publicdb":
        options.update(cohorts=fixture["cohorts"], target_feature=TARGET)
    else:
        options.update(input_matrix=cohort["expression"], clinical_table=cohort["clinical"])
        if module == "single_gene":
            options.update(gene=TARGET)
        else:
            options.update(target_feature=TARGET, cutpoint_method="optimal")
    samplesheet = out / "samplesheet.tsv"
    clinical[["sample_id", "condition"]].assign(cohort_id="discovery").to_csv(samplesheet, sep="\t", index=False)
    return dict(project={"name": module, "organism": "human", "output_dir": str(out / "run")},
                samples={"samplesheet": str(samplesheet)}, design={"control": "low_signal", "case": "high_signal"},
                resources={"msigdb": fixture["gmt"]}, modules={module: options}, report={"embed_images": True})


def dump_config(out, config, name="project"):
    path = out / f"{name}.yaml"
    path.write_text(yaml.safe_dump(config, allow_unicode=True))
    return path


def check_backend(run, case):
    manifest = json.loads((run / "run_manifest.json").read_text())["modules"][0]
    assert manifest["prognosis"]["status"] == "ready", manifest["prognosis"]
    assert manifest["prognosis"]["target"] == TARGET
    artifacts = manifest["artifacts"]
    assert all(Path(path).is_file() for path in artifacts["figures"].values())
    read = lambda key: pd.read_table(artifacts["tables"][key])
    cox = read("cox_multivariable").query("term == 'target_per_sd'").iloc[0]
    assert cox.status == "ready" and cox.ci_low > 1 and cox.c_index > 0.70
    ph = read("cox_ph_test").query("term == 'GLOBAL' and model == 'continuous_adjusted'").iloc[0]
    assert ph.status == "ready" and 0 <= ph.p <= 1
    auc = read("time_roc_auc")
    assert auc.status.eq("ready").all() and auc.auc.gt(0.70).all() and len(auc) == len(HORIZONS)
    assert {"km_curve", "cox_forest_plot", "time_roc_curve"} <= artifacts["figures"].keys()
    assert len(read("km_number_at_risk")) == 10
    details = dict(hr=cox.hr, ci=[cox.ci_low, cox.ci_high], c_index=cox.c_index, ph_global_p=ph.p,
                   ph_p_values=read("cox_ph_test").query("model == 'continuous_adjusted'").set_index("term").p.to_dict(),
                   auc=auc.set_index("horizon").auc.to_dict(), n=int(cox.n_samples), events=int(cox.n_events))
    if case == "clinical_assoc":
        cuts = read("cutpoint_summary").set_index("method")
        assert set(cuts.index) == {"median", "optimal"} and cuts.loc["optimal", "optimistic_p_warning"]
        assert cuts.loc["optimal", "primary"] and {"km_curve_median", "subgroup_cox_forest"} <= artifacts["figures"].keys()
        sub = read("subgroup_cox")
        assert sub.status.eq("ready").all() and sub.p_interaction.between(0, 1).all()
        details["subgroups"] = sub[["subgroup", "level", "hr", "ci_low", "ci_high", "p_interaction"]].to_dict("records")
        details["optimal_cutpoint"] = float(cuts.loc["optimal", "threshold"])
    if case == "single_gene":
        assert read("single_gene_summary").gene.eq(TARGET).all()
        assert read("single_gene_group_comparison").gene.eq(TARGET).all()
        coexpression = read("single_gene_coexpression_top")
        assert coexpression.gene.eq(TARGET).all() and coexpression.spearman_r.gt(0.7).any() and coexpression.spearman_r.lt(-0.7).any()
        assert {"single_gene_expression", "single_gene_coexpression"} <= artifacts["figures"].keys()
        assert manifest["prognosis"]["enrichment_status"] == "ready" and len(read("enrichment_results")) > 0
        details["enrichment_terms"] = len(read("enrichment_results"))
    if case == "publicdb":
        validation = read("multi_cohort_validation")
        assert len(validation) == 3 and validation.status.eq("ready").all()
        assert validation.direction_consistent.all() and validation.ci_low.gt(1).all()
        assert validation.prediction_c_index.gt(0.70).all()
        assert validation.filter(like="ipcw_auc_at_").gt(0.70).all().all()
        meta = read("multi_cohort_meta_hr")
        assert len(meta) == 2 and meta.status.eq("ready").all() and meta.i2.between(0, 100).all()
        assert "multi_cohort_forest" in artifacts["figures"]
        assert validation.adjusted_status.eq("ready").all() and validation.adjusted_ci_low.gt(1).all()
        assert validation.prediction_status.eq("ready").all()
        cohort_fields = ["cohort_id", "role", "n_samples", "n_events", "logrank_p", "hr", "ci_low", "ci_high",
                         "adjusted_hr", "adjusted_ci_low", "adjusted_ci_high", "c_index", "adjusted_c_index",
                         "prediction_c_index", "direction_consistent", *[f"ipcw_auc_at_{h}" for h in HORIZONS]]
        details.update(cohorts=validation[cohort_fields].to_dict("records"), meta=meta.to_dict("records"))
    return details


def run_case(out, case):
    out.mkdir(parents=True, exist_ok=True)
    fixture = generate(out / "fixture")
    settings = config_for(out, case, fixture, production=True)
    config = dump_config(out, settings)
    request = dump_config(out, {"scope": "internal_rehearsal", "dataset_type": "synthetic_benchmark",
                                "patient_data": False, "customer_delivery": False}, "analysis_request")
    job = cli(out, "prepare", "prepare-job", "--root", out, "--job-id", case, "--config", config, "--analysis-request", request)
    config = Path(job["config_path"])
    run = Path(job["directories"]["runs"]) / case
    cli(out, "approval_denied", "run", "--config", config, expected=1)
    assert "approval" in (out / "approval_denied.err").read_text().lower()
    assert not (run / "run_manifest.json").exists()
    Path(job["approval_template"]).write_text(json.dumps({
        "approved": True, "approved_by": "internal-order-rehearsal", "approved_at": datetime.now(timezone.utc).isoformat(),
        "project_id": case, "input_path": str(config), "output_dir": str(run),
        "delivery_scope": "internal_rehearsal", "reason": "纯合成非患者生存基准内部验收",
    }, ensure_ascii=False))
    cli(out, "run", "run", "--config", config, "--threads", os.getenv("SLURM_CPUS_PER_TASK", "2"))
    details = check_backend(run, case)
    package = Path(job["directories"]["deliverables"]) / "customer"
    cli(out, "package", "customer-package", "--run-dir", run)
    verify_report(run / "reports/report.html")
    verify_report(package / "report.html")
    key = {"clinical_assoc": "cox_multivariable", "single_gene": "single_gene_coexpression",
           "publicdb": "multi_cohort_validation"}[case]
    verify_customer_package(package, key, ("cox_forest_plot", "time_roc_curve"))
    delivery = cli(out, "delivery", "delivery-check", "--run-dir", run)
    assert delivery["delivery_allowed"] and not delivery["summary"]["fail"], delivery
    repro = cli(out, "repro", "export-repro", "--run-dir", run, "--checksum-max-mb", "1024")
    checks = pd.read_table(repro["input_checksums"])
    selected = fixture["cohorts"] if case == "publicdb" else fixture["cohorts"][:1]
    expected_paths = [fixture["gmt"], *(row[key] for row in selected for key in ("expression", "clinical"))]
    for path in expected_paths:
        hashed = checks[checks.path == path]
        assert len(hashed) and hashed.checksum_status.eq("hashed").all()
        assert hashed.sha256.eq(fixture["sha256"][path]).all()
    checked_files = checks[checks.checksum_status == "hashed"].drop_duplicates("path")
    for row in checked_files.itertuples():
        assert row.sha256 == hashlib.sha256(Path(row.path).read_bytes()).hexdigest()
    subprocess.run(["bash", "-n", repro["rerun_script"]], check=True)
    with (out / "rebuild_report.log").open("w") as log:
        subprocess.run([repro["rerun_script"], "report"], stdout=log, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ, "ULTIMATE_ENV": str(Path(sys.executable).parent.parent)})
    verify_report(run / "reports/report.html")
    if case == "publicdb":
        # The production gate binds an approval to the alternate snapshot path.
        snapshot = run / "reproducible_code/config_snapshot.yaml"
        rerun_approval = out / "snapshot_approval.json"
        approval = json.loads(Path(job["approval_template"]).read_text())
        approval["input_path"] = str(snapshot)
        rerun_approval.write_text(json.dumps(approval))
        model_table = run / "results/tables/publicdb/multi_cohort_validation.tsv"
        before = pd.read_table(model_table)
        with (out / "rebuild_full.log").open("w") as log:
            subprocess.run([repro["rerun_script"], "full"], stdout=log, stderr=subprocess.STDOUT, check=True,
                           env={**os.environ, "ULTIMATE_ENV": str(Path(sys.executable).parent.parent),
                                "ULTIMATE_RERUN_APPROVAL": str(rerun_approval), "ULTIMATE_ALLOW_OVERWRITE": "1"})
        pd.testing.assert_frame_equal(before, pd.read_table(model_table), check_exact=False, rtol=1e-10)
        details["offline_full_rerun"] = "passed"
    details.update(delivery=delivery["summary"], verified_inputs=len(checked_files), required_fixture_hashes=len(expected_paths),
                   internal_path_hits=0, embedded_pngs=len(re.findall(r"<img\b", (package / "report.html").read_text())),
                   run=str(run), package=str(package), dataset_type=fixture["dataset_type"])
    (out / "prognosis_verification.json").write_text(json.dumps(details, indent=2, allow_nan=False))
    print(json.dumps(details, indent=2, allow_nan=False))


def run_negative(out):
    from ultimate.bulk import run_bulk_module
    from ultimate.config import normalize_config
    from ultimate.survival_backend import run_survival_analysis

    out.mkdir(parents=True, exist_ok=True)
    fixture = generate(out / "fixture")
    results = {}
    for module, key, value in [("publicdb", "cohorts.2.clinical", "gs://offline.invalid/clinical.tsv"),
                               ("clinical_assoc", "clinical_table", "https://offline.invalid/clinical.tsv"),
                               ("single_gene", "gene", "NOT_IN_SYNTHETIC_MATRIX")]:
        target_dir = out / module
        target_dir.mkdir()
        config = config_for(target_dir, module, fixture)
        options = config["modules"][module]
        if module == "publicdb":
            options["cohorts"] = [dict(row) for row in options["cohorts"]]
            options["cohorts"][2]["clinical"] = value
        else:
            options[key] = value
        config_path = dump_config(target_dir, config)
        cli(target_dir, "run", "run", "--config", config_path)
        run = target_dir / "run"
        manifest = json.loads((run / "run_manifest.json").read_text())
        row = manifest["modules"][0]
        if module == "single_gene":
            assert row["prognosis"]["status"] == "skipped"
            assert row["prognosis"]["reason"] == f"target_gene_not_found:{value}"
            assert "km_curve" not in row["artifacts"]["figures"]
        else:
            assert row["status"] == "blocked" and row["skip_reasons"] == [f"remote_url_not_allowed:{key}"], row
        assert not manifest["delivery_allowed"]
        cli(target_dir, "delivery", "delivery-check", "--run-dir", run, expected=1)
        results[module] = row["prognosis"]["reason"]

    cohort = fixture["cohorts"][0]
    frame = pd.read_table(cohort["clinical"])
    matrix = pd.read_table(cohort["expression"], index_col=0)
    for label, clinical, expected in [
        ("missing_survival", frame.drop(columns=["event", "survival_time"]), "missing_survival_columns"),
        ("low_events", frame.assign(event=np.arange(len(frame)) == 0), "insufficient_events"),
    ]:
        result = run_survival_analysis(clinical, matrix.loc[TARGET], figures_dir=out / label / "figures",
                                       tables_dir=out / label / "tables", label=TARGET, options={})
        assert result.status == "skipped" and result.reason.startswith(expected) and not result.figures
        results[label] = result.reason
    guard = out / "guards"
    guard.mkdir()
    config = config_for(guard, "clinical_assoc", fixture)
    frame["constant"] = 1
    frame["small_group"] = np.where(np.arange(len(frame)) < 3, "rare", "common")
    frame["age_copy"] = frame.age
    path = guard / "clinical.tsv"
    frame.to_csv(path, sep="\t", index=False)
    config["modules"]["clinical_assoc"].update(clinical_table=str(path), covariates=["age", "age_copy", "constant"],
                                              subgroup_variables=["small_group"], cutpoint_method="median",
                                              survival_engine="r_survival")
    normalized = normalize_config(config, guard)
    run = run_bulk_module(module_name="clinical_assoc", config=normalized, samples=frame[["sample_id", "condition"]], output_dir=guard / "run")
    assert run["prognosis"]["engine"] == "r_survival" and run["prognosis"]["status"] == "ready", run["prognosis"]
    tables = run["artifacts"]["tables"]
    covariates = pd.read_table(tables["cox_covariates"]).set_index("covariate")
    assert covariates.loc["constant", "reason"] == "zero_variance"
    assert covariates.loc["age_copy", "reason"] == "collinear_covariate"
    small = pd.read_table(tables["subgroup_cox"]).set_index("level").loc["rare"]
    assert small.status == "skipped" and pd.isna(small.hr)
    ph = pd.read_table(tables["cox_ph_test"]).query("model == 'continuous_adjusted' and term == 'GLOBAL'").iloc[0]
    assert ph.status == "ready" and 0 <= ph.p <= 1
    assert not run["delivery_allowed"]
    results.update(r_survival_global_ph_p=ph.p, constant=covariates.loc["constant", "reason"],
                   collinear=covariates.loc["age_copy", "reason"], subgroup=small.reason, delivery_allowed=False)
    (out / "prognosis_verification.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", required=True, choices=["clinical_assoc", "single_gene", "publicdb", "negative"])
    args = parser.parse_args()
    if args.case == "negative":
        run_negative(args.out)
    else:
        run_case(args.out, args.case)
