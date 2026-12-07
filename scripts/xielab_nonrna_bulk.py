#!/usr/bin/env python3
"""Run the public CLI and verify known-truth non-RNA bulk artifacts offline."""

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

from prepare_xielab_nonrna_bulk_fixture import DATASET, generate
from xielab_multiomics_real import verify_customer_package
from xielab_order_rehearsal import verify_report
from xielab_prognosis import cli, dump_config


THREADS = os.getenv("SLURM_CPUS_PER_TASK", "2")
BACKENDS = {"proteomics": "proteomics.de.limma_optional", "methylation": "methylation.dmp.limma_beta", "wgcna": "wgcna.blockwiseModules"}


def config_for(out, module, fixture, level="production_backend"):
    options = dict(enabled=True, analysis_level=level, preset="publication", raw={"enabled": False},
                   input_matrix=fixture[module]["matrix"])
    if module == "proteomics":
        options.update(input_scale="intensity", batch_column="batch", block_column="subject_id",
                       imputation="minprob", imputation_seed=11, normalization="median_center")
    elif module == "methylation":
        options.update(batch_column="batch", probe_annotation=fixture[module]["annotation"])
    elif module == "wgcna":
        options.update(trait_columns=["condition", "continuous_score", "ordinal_grade"],
                       trait_levels={"ordinal_grade": ["low", "middle", "high"]})
    return dict(project={"name": module, "organism": "human", "output_dir": str(out / "run"), "is_demo": False},
                samples={"samplesheet": fixture["samplesheet"]}, resources={"msigdb": fixture[module]["gmt"]},
                modules={module: options}, report={"embed_images": True})


def results(run):
    manifest = json.loads((run / "run_manifest.json").read_text())
    module = manifest["modules"][0]
    artifacts = module["artifacts"]

    def table(key):
        return pd.read_table(artifacts["tables"][key])

    return manifest, module, artifacts, table


def verify_model(run, name, fixture):
    _, module, artifacts, table = results(run)
    execution = next(row for row in module["backend_execution"] if row["backend_id"] == BACKENDS[name])
    assert execution["status"] == "ready", execution
    assert all(Path(path).is_file() and Path(path).suffix == ".png" for path in artifacts["figures"].values())
    truth = fixture[name]
    if name == "proteomics":
        fitted = table("limma_de_results").set_index("protein_id")
        assert fitted.method.eq("limma::lmFit+eBayes (R)").all() and fitted.ebayes_mode.eq("trend_robust").all()
        methods = table("method_summary").set_index("field")["value"]
        assert methods["batch_column"] == "batch" and methods["block_column"] == "subject_id"
        assert np.isfinite(float(methods["block_correlation"]))
        diagnostic = table("proteomics_missingness_diagnostic").iloc[0]
        assert diagnostic.overall_missing_fraction > 0 and diagnostic.spearman_rho < -.45 and diagnostic.pvalue < .05
        expected = pd.Series(truth["true_effects"])
        hits = fitted.reindex(expected.index)
        detected = hits.padj.lt(.05)
        assert detected.mean() >= .85 and np.sign(hits.loc[detected, "logFC"]).eq(expected[detected]).all()
        sensitivity = table("proteomics_imputation_sensitivity")
        assert len(sensitivity) == len(fitted) and sensitivity.imputed_fraction.gt(0).any()
        assert sensitivity.logFC_pearson_r.iloc[0] > .7
        assert table("enrichment_backend_status").status.eq("ready").all()
        assert len(table("ppi_export")) > 0
        return dict(missing_fraction=diagnostic.overall_missing_fraction, mnAR_rho=diagnostic.spearman_rho,
                    missingness_pvalue=diagnostic.pvalue, truth_hits=int(detected.sum()), truth_total=len(expected),
                    direction_accuracy=1.0, logFC_sensitivity_r=sensitivity.logFC_pearson_r.iloc[0],
                    significant_overlap=int(sensitivity.significant_overlap_n.iloc[0]),
                    significant_jaccard=sensitivity.significant_overlap_jaccard.iloc[0],
                    imputation_dependent_hits=int(sensitivity.imputation_dependent_hit.sum()))
    if name == "methylation":
        fitted = table("dmp_limma_results").set_index("probe_id")
        expected = pd.Series(truth["true_effects"])
        dmp = fitted.reindex(expected.index)
        assert dmp.padj.lt(.05).all() and np.sign(dmp.beta_delta).eq(expected).all()
        assert dmp.annotation_status.eq("annotated_local_manifest").all()
        raw_beta = pd.read_table(truth["matrix"], index_col=0)
        control = pd.read_table(fixture["samplesheet"]).query("condition == 'control'").sample_id
        assert np.isclose(fitted.loc["cg000000", "mean_beta_control"], raw_beta.loc["cg000000", control].mean())
        assert np.isnan(table("m_value_matrix").iloc[0, 1])
        regions = table("methylation_dmr_results").set_index("region_id")
        expected = pd.Series(truth["true_regions"])
        hits = regions.reindex(expected.index)
        assert hits.padj.lt(.05).all() and np.sign(hits.mean_beta_delta).eq(expected).all()
        assert hits.consistent_direction_fraction.eq(1).all()
        summary = table("methylation_region_summary")
        assert {"hyper", "hypo"} == set(summary.direction)
        assert table("methylation_gene_set_enrichment").query("term == 'METHYLATION_SIGNAL'").padj.lt(.05).any()
        return dict(dmp_truth_hits=len(dmp), dmr_truth_hits=len(hits),
                    dmr_mean_beta_delta=hits.mean_beta_delta.to_dict(), dmr_fdr=hits.padj.to_dict(),
                    region_distribution=summary[["annotation_field", "category", "direction", "n_dmp"]].to_dict("records"))
    assignments = table("wgcna_module_assignments").set_index("feature_id")
    matched = assignments.reindex(truth["trait_module"]).module.value_counts().idxmax()
    assert matched != "grey" and assignments.reindex(truth["trait_module"]).module.eq(matched).mean() > .9
    associations = table("wgcna_trait_associations").query("module == @matched").set_index("trait")
    hits = associations.loc[["condition", "continuous_score"]]
    assert hits.r.abs().gt(.7).all() and hits.padj.lt(.05).all()
    hubs = table("wgcna_hub_genes").query("module == @matched")
    hub_hits = sorted(set(hubs.feature_id) & set(truth["hubs"]))
    assert len(hub_hits) >= 2
    pathway = table("wgcna_module_enrichment").query("module == @matched and term == 'TRAIT_MODULE'")
    assert pathway.padj.lt(.05).any()
    assert len(table("wgcna_soft_threshold")) == 20
    return dict(softPower=int(table("wgcna_backend_status").softPower.iloc[0]), module_count=int(assignments.module.ne("grey").groupby(assignments.module).any().sum()),
                truth_module=matched, trait_associations=hits[["r", "padj", "n_samples"]].to_dict("index"),
                true_hubs=hub_hits, truth_pathway_fdr=float(pathway.padj.iloc[0]))


def verify_delivery(out, run, name, fixture, package, approval):
    cli(out, "package", "customer-package", "--run-dir", run)
    for report in (run / "reports/report.html", package / "report.html"):
        verify_report(report)
    key, figures = {
        "proteomics": ("proteomics_imputation_sensitivity", ("proteomics_missingness_qc", "proteomics_ma_plot")),
        "methylation": ("methylation_dmr_results", ("methylation_manhattan", "methylation_region_summary")),
        "wgcna": ("wgcna_hub_genes", ("wgcna_soft_threshold", "wgcna_module_trait_heatmap")),
    }[name]
    verify_customer_package(package, key, figures)
    report = (package / "report.html").read_text()
    expected = {"proteomics": "MNAR", "methylation": "gometh", "wgcna": "因果关系"}[name]
    assert expected in report
    delivery = cli(out, "delivery", "delivery-check", "--run-dir", run)
    assert delivery["delivery_allowed"] and delivery["summary"]["fail"] == 0
    repro = cli(out, "repro", "export-repro", "--run-dir", run)
    checks = pd.read_table(repro["input_checksums"])
    required = {"samples.samplesheet": fixture["samplesheet"], f"modules.{name}.input_matrix": fixture[name]["matrix"],
                "resources.msigdb": fixture[name]["gmt"]}
    if name == "methylation":
        required[f"modules.{name}.probe_annotation"] = fixture[name]["annotation"]
    verified = checks.loc[checks.checksum_status.eq("hashed")]
    by_key = verified.set_index("key")
    assert set(required) <= set(by_key.index)
    for key, source in required.items():
        assert hashlib.sha256(Path(source).read_bytes()).hexdigest() == by_key.loc[key, "sha256"], key
    verified = verified.drop_duplicates("path")
    for row in verified.itertuples():
        assert hashlib.sha256(Path(row.path).read_bytes()).hexdigest() == row.sha256, row.path
    subprocess.run(["bash", "-n", repro["rerun_script"]], check=True)
    details = dict(delivery=delivery["summary"], internal_path_hits=0, verified_checksums=len(verified),
                   required_checksums=len(required), embedded_pngs=len(re.findall(r"data:image/png;base64,", report)))
    if name == "wgcna":
        snapshot_approval = out / "snapshot_approval.json"
        snapshot_approval.write_text(json.dumps({**approval, "input_path": str(run / "reproducible_code/config_snapshot.yaml")}))
        keys = ("wgcna_module_assignments", "wgcna_trait_associations", "wgcna_hub_genes", "wgcna_module_enrichment")
        before = {key: results(run)[3](key) for key in keys}
        with (out / "rebuild_full.log").open("w") as log:
            subprocess.run([repro["rerun_script"], "full"], check=True, stdout=log, stderr=subprocess.STDOUT,
                           env={**os.environ, "ULTIMATE_ENV": str(Path(sys.executable).parent.parent),
                                "ULTIMATE_RERUN_APPROVAL": str(snapshot_approval), "ULTIMATE_ALLOW_OVERWRITE": "1"})
        for key in keys:
            pd.testing.assert_frame_equal(before[key], results(run)[3](key), check_exact=False, rtol=1e-10)
        details["offline_full_rerun"] = "passed"
    return details


def run_case(out, name, fixture):
    out.mkdir(parents=True, exist_ok=True)
    config = dump_config(out, config_for(out, name, fixture))
    request = dump_config(out, dict(scope="internal_rehearsal", dataset_type=DATASET, patient_data=False, customer_delivery=False),
                          "analysis_request")
    job = cli(out, "prepare", "prepare-job", "--root", out, "--job-id", name, "--config", config, "--analysis-request", request)
    config = Path(job["config_path"])
    run = Path(job["directories"]["runs"]) / name
    approval = dict(approved=True, approved_by="internal-order-rehearsal", approved_at=datetime.now(timezone.utc).isoformat(),
                    project_id=name, input_path=str(config), output_dir=str(run), delivery_scope="internal_rehearsal",
                    reason="纯合成非患者基准内部验收")
    Path(job["approval_template"]).write_text(json.dumps(approval))
    cli(out, "run", "run", "--config", config, "--threads", THREADS)
    details = verify_model(run, name, fixture)
    details.update(verify_delivery(out, run, name, fixture, Path(job["directories"]["deliverables"]) / "customer", approval))
    if name == "proteomics":
        modes = {}
        for mode in ("none", "knn", "minprob"):
            target = out / f"model_{mode}"
            target.mkdir()
            settings = config_for(target, name, fixture, "validated_backend")
            settings["modules"][name]["imputation"] = mode
            cli(target, "run", "run", "--config", dump_config(target, settings), "--threads", THREADS)
            _, _, _, table = results(target / "run")
            fitted = table("limma_de_results")
            assert fitted.method.eq("limma::lmFit+eBayes (R)").all() and fitted.padj.notna().any()
            modes[mode] = int(fitted.padj.lt(.05).sum())
            if mode == "minprob":
                pd.testing.assert_frame_equal(fitted, results(run)[3]("limma_de_results"), check_exact=False, rtol=1e-10)
        details["mode_significant_counts"] = modes
        details["minprob_same_seed_identical"] = True
    details.update(dataset_type=DATASET, run=str(run))
    return details


def negative(out, fixture):
    checks = {}
    for case, module, key, url in (
        ("remote_annotation", "methylation", "probe_annotation", "https://example.invalid/probes.tsv"),
        ("remote_matrix", "proteomics", "input_matrix", "s3://unreachable/matrix.tsv"),
        ("remote_samplesheet", "wgcna", "samplesheet", "gs://unreachable/samples.tsv"),
        ("remote_gmt", "proteomics", "msigdb", "ftp://example.invalid/reference.gmt"),
    ):
        target = out / case
        target.mkdir()
        config = config_for(target, module, fixture, "validated_backend")
        section = config["samples"] if key == "samplesheet" else config["resources"] if key == "msigdb" else config["modules"][module]
        section[key] = url
        path = dump_config(target, config)
        cli(target, "preflight", "preflight", "--config", path)
        preflight = json.loads((target / "preflight.json").read_text())
        assert preflight["status"].startswith("blocked:remote_url_not_allowed"), preflight["status"]
        checks[case] = preflight["status"]
        cli(target, "run", "run", "--config", path, expected=1)
        assert "remote_url_not_allowed" in (target / "run.err").read_text()
    for case, module, n in (("few_replicates", "proteomics", 2), ("few_samples", "wgcna", 12),
                            ("invalid_beta", "methylation", 36), ("missing_annotation", "methylation", 36),
                            ("collinear_batch", "proteomics", 36)):
        target = out / case
        target.mkdir()
        config = config_for(target, module, fixture, "validated_backend")
        sheet = pd.read_table(fixture["samplesheet"]).iloc[:n].copy()
        options = config["modules"][module]
        if case == "collinear_batch":
            sheet["batch"] = sheet["condition"]
        if case == "invalid_beta":
            bad = target / "invalid.tsv"
            (pd.read_table(fixture[module]["matrix"], index_col=0) * 15).to_csv(bad, sep="\t")
            options["input_matrix"] = str(bad)
        if case == "missing_annotation":
            options.pop("probe_annotation")
        config["samples"]["samplesheet"] = str(target / "samples.tsv")
        sheet.to_csv(config["samples"]["samplesheet"], sep="\t", index=False)
        path = dump_config(target, config)
        command = [sys.executable, "-m", "ultimate.cli", "run", "--config", str(path), "--threads", THREADS]
        proc = subprocess.run(command, capture_output=True, text=True)
        (target / "run.json").write_text(proc.stdout)
        (target / "run.err").write_text(proc.stderr)
        run = target / "run"
        if not (run / "run_manifest.json").exists():
            raise RuntimeError(proc.stderr[-4000:])
        manifest, result, _, table = results(run)
        assert not manifest["delivery_allowed"]
        if case == "invalid_beta":
            assert result["status"] == "blocked" and result["non_delivery_reason"] == "invalid_beta_range"
            checks[case] = result["non_delivery_reason"]
        elif case == "missing_annotation":
            assert table("dmp_limma_results").padj.notna().any()
            checks[case] = table("methylation_dmr_results").reason.iloc[0]
            assert checks[case] == "missing_probe_annotation"
        else:
            row = next(row for row in result["backend_execution"] if row["backend_id"] == BACKENDS[module])
            assert row["status"] == "skipped"
            checks[case] = row["reason"]
            assert {"few_replicates": "insufficient_replicates", "few_samples": "insufficient_samples", "collinear_batch": "collinear"}[case] in row["reason"]
        if case == "missing_annotation":
            cli(target, "delivery", "delivery-check", "--run-dir", run, expected=1)
            assert not json.loads((target / "delivery.json").read_text())["delivery_allowed"]
    checks["unapproved_delivery"] = False
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", required=True, choices=(*BACKENDS, "negative"))
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    fixture = generate(out / "fixture")
    evidence = negative(out, fixture) if args.case == "negative" else run_case(out, args.case, fixture)
    (out / "verification.json").write_text(json.dumps(evidence, indent=2, allow_nan=False))
    print(json.dumps(evidence, indent=2, allow_nan=False))
