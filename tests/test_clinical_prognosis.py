"""Numerical, offline-input and artifact regressions on synthetic samples."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ultimate.clinical_prognosis import feature_associations, feature_score
from ultimate.config import load_samples, normalize_config
from ultimate.modules.runner import run_module
from ultimate.prognosis_statistics import harrell_c_index, ipcw_roc, pool_log_hr
from ultimate.report import _load_module_visuals
from ultimate.reproducibility import _write_input_checksums
from ultimate.survival_backend import run_survival_analysis


def test_ipcw_matches_unweighted_binary_auc_and_handles_score_ties():
    sklearn = pytest.importorskip("sklearn.metrics")
    time = np.array([3, 5, 6, 9, 12, 13, 16, 20, 24, 30, 40, 50])
    score = np.array([0.9, 0.6, 0.6, 0.8, 0.7, 0.1, 0.9, 0.3, 0.6, 0.8, 0.3, 0.1])
    auc, _ = ipcw_roc(time, np.ones_like(time), score, [12, 14, 17])
    for row in auc.itertuples():
        assert row.auc == pytest.approx(sklearn.roc_auc_score(time <= row.horizon, score), abs=1e-6)


def test_ipcw_tied_censoring_uses_left_limit_and_weighted_midrank():
    # At t=4: cases at 1, 2 and 4 carry weights 1, 1, and 5/4.
    time = np.array([1, 2, 2, 4, 5, 7])
    event = np.array([1, 1, 0, 1, 1, 0])
    scores = np.array([1, 3, 8, 2, 2, 4])
    result, curves = ipcw_roc(time, event, scores, [4, 7], min_count=1)
    assert result.iloc[0].auc == pytest.approx((0 + 1 + (5 / 4) * 0.5) / ((1 + 1 + 5 / 4) * 2))
    assert result.iloc[0].n_censored_before_t == 1
    assert result.iloc[1].reason == "insufficient_cases_or_controls"
    assert all((np.diff(axis) >= 0).all() for axis in curves[4])
    assert harrell_c_index(time, event, scores) == pytest.approx(2.5 / 12)


def test_r_coefficient_schema_ignores_jsonlite_row_names(monkeypatch):
    from ultimate.prognosis_statistics import EVENT, TARGET, TIME, fit_cox

    records = [dict(_row=f"x{i}", term=f"x{i}", log_hr="0.6", se=0.1, p=0.04) for i in range(2)]
    monkeypatch.setattr("ultimate.prognosis_statistics._r_cox", lambda *args: {
        "status": "ready", "coefficients": records, "c_index": 0.75, "log_likelihood": -4.5,
        "ph": [{"_row": "GLOBAL", "term": "GLOBAL", "test_statistic": 1.0, "p": 0.55}],
    })
    design = pd.DataFrame({TIME: range(1, 21), EVENT: [0, 1] * 10, TARGET: range(20), "age": [5, 6, 8, 9] * 5})
    result = fit_cox(design, "r_survival", "publicdb")
    assert result.ready
    assert list(result.coefficients.index) == [TARGET, "age"]
    assert result.coefficients.loc[TARGET, "log_hr"] == 0.6
    assert result.ph.iloc[0].p == 0.55


def test_dersimonian_laird_matches_manual_example():
    result = pool_log_hr([(0, 0.1), (1, 0.2), (2, 0.2)])
    a, b = result
    assert a["log_hr"] == pytest.approx(0.5)
    assert a["q"] == pytest.approx(87.5)
    assert a["i2"] == pytest.approx(100 * (87.5 - 2) / 87.5)
    assert a["tau2"] == pytest.approx(85.5 / 75)
    weights = 1 / (np.array([0.01, 0.04, 0.04]) + a["tau2"])
    assert b["log_hr"] == pytest.approx(np.average([0, 1, 2], weights=weights))
    assert b["ci_low"] < b["hr"] < b["ci_high"]


@pytest.fixture
def benchmark():
    rng = np.random.default_rng(9541)
    ids = [f"S{i}" for i in range(320)]
    target = rng.normal(size=len(ids))
    age = rng.normal(50, 5, len(ids))
    stage = rng.choice(["early", "late"], size=len(ids))
    time = rng.exponential(30 * np.exp(-1.3 * target - 0.08 * (age - 50) - .55 * (stage == "late")))
    censor = rng.uniform(10, 90, len(ids))
    clinical = pd.DataFrame(dict(sample_id=ids, age=age, age_copy=age, stage=stage, constant=1,
                                 survival_time=np.minimum(time, censor), event=(time <= censor).astype(int),
                                 condition=np.where(target > 0, "A", "B")))
    matrix = pd.DataFrame([rng.normal(size=len(ids)), target, target + rng.normal(0, .1, len(ids)), -target],
                          index=["FIRST", "RISK", "SAME", "OPPOSITE"], columns=ids)
    return matrix, clinical


def test_cox_ph_roc_and_cutpoint(benchmark, tmp_path):
    pytest.importorskip("lifelines")
    matrix, clinical = benchmark
    fit = run_survival_analysis(clinical.sample(frac=1), matrix.loc["RISK"], figures_dir=tmp_path / "fig",
                                tables_dir=tmp_path / "tab", label="RISK",
                                options=dict(covariates=["age", "stage", "age_copy", "constant"],
                                             time_horizons=[12, 24, 45], cutpoint_method="optimal"))
    assert fit.status == "ready"
    tables = {name: pd.read_table(path) for name, path in fit.tables.items()}
    coefs = tables["cox_multivariable"].set_index("term")
    risk = coefs.loc["target_per_raw_unit"]
    assert risk.ci_low > 1 and risk.ci_low < np.exp(1.3) < risk.ci_high
    assert risk.c_index > .7 and tables["time_roc_auc"].auc.gt(.7).all()
    assert {"target_per_sd", "GLOBAL", "stage=late"} <= set(tables["cox_ph_test"].term)
    assert tables["cox_ph_test"].p.dropna().between(0, 1).all()
    assert fit.diagnostics["reference_levels"] == {"stage": "early"}
    exclusions = tables["cox_covariates"].set_index("covariate")
    assert exclusions.loc["age_copy", "reason"] == "collinear_covariate"
    assert exclusions.loc["constant", "reason"] == "zero_variance"
    cuts = tables["cutpoint_summary"].set_index("method")
    assert cuts.loc["optimal", "optimistic_p_warning"]
    assert cuts.loc["optimal", "n_high"] >= len(clinical) * .1
    assert cuts.loc["optimal", "n_low"] >= len(clinical) * .1
    assert tables["km_number_at_risk"].shape == (10, 3)
    assert all(Path(path).is_file() for path in fit.figures.values())


@pytest.mark.parametrize("reason", ["missing_survival_columns", "insufficient_events", "constant_feature"])
def test_survival_guards(benchmark, tmp_path, reason):
    matrix, clinical = benchmark
    score = matrix.loc["RISK"]
    if reason == "missing_survival_columns":
        clinical = clinical.drop(columns="event")
    elif reason == "insufficient_events":
        clinical["event"] = 0
    else:
        score = score * 0
    result = run_survival_analysis(clinical, score, figures_dir=tmp_path / "fig",
                                   tables_dir=tmp_path / "tab", label="RISK", options={})
    assert result.status == "skipped" and result.reason.startswith(reason)
    assert not result.figures and result.cox_hr is None


def test_single_gene_target_stays_locked_and_report_uses_paths(benchmark, tmp_path):
    pytest.importorskip("lifelines")
    matrix, clinical = benchmark
    matrix.rename_axis("feature_id").to_csv(tmp_path / "matrix.tsv", sep="\t")
    clinical.to_csv(tmp_path / "clinical.tsv", index=False, sep="\t")
    settings = dict(enabled=True, input_matrix="matrix.tsv", clinical_table="clinical.tsv", gene="RISK")
    config = normalize_config(dict(modules={"single_gene": settings}), tmp_path)
    run = tmp_path / "run"
    manifest = run_module(module_name="single_gene", config=config, output_dir=run, samples=clinical)
    artifacts = manifest["artifacts"]
    assert "survival_status" not in artifacts["figures"]
    assert all(Path(path).is_file() for path in artifacts["figures"].values())
    for key, column in [("single_gene_summary", "gene"), ("single_gene_group_comparison", "gene"),
                        ("single_gene_coexpression", "gene"), ("time_roc_auc", "feature"), ("cox_univariate", "feature")]:
        table = pd.read_table(artifacts["tables"][key])
        assert set(table[column]) == {"RISK"}
    visual = _load_module_visuals({"modules": [manifest]}, run)["single_gene"]
    assert {row["key"] for row in visual["tables"]} >= {"cox_univariate", "single_gene_coexpression", "time_roc_auc"}
    assert all(figure["data_uri"].startswith("data:image/png;base64,") for figure in visual["figures"])
    config["modules"]["single_gene"]["gene"] = "MISSING"
    skipped = run_module(module_name="single_gene", config=config, output_dir=tmp_path / "skipped", samples=clinical)
    assert skipped["status"] == "skipped" and skipped["prognosis"]["reason"] == "target_gene_not_found:MISSING"
    assert "km_curve" not in skipped["artifacts"]["figures"]


def test_associations_exclude_id_and_outcomes(benchmark):
    matrix, clinical = benchmark
    output = feature_associations(matrix.loc[["RISK"]], clinical)
    assert not set(output.clinical_variable) & {"sample_id", "survival_time", "event"}
    assert set(output.query("clinical_variable == 'age'").method) == {"pearson", "spearman"}
    assert set(output.query("clinical_variable == 'stage'").method) == {"mann_whitney_u", "welch_t"}
    assert output.fdr.between(0, 1).all()


@pytest.mark.parametrize("url", ["http://example.invalid/x", "HTTPS://example.invalid/x", "ftp://example.invalid/x",
                                 "s3://example.invalid/x", "gs://example.invalid/x"])
def test_cohort_remote_is_blocked_before_ingestion(url, tmp_path, monkeypatch):
    cfg = normalize_config(dict(modules={"publicdb": {"enabled": True, "cohorts": [
        {"cohort_id": "d", "expression": "matrix.tsv", "clinical": url}]}}), tmp_path)

    def unexpected(*args, **kwargs):
        pytest.fail("blocked input must not be ingested")

    monkeypatch.setattr("ultimate.bulk._load_bulk_inputs", unexpected)
    result = run_module(module_name="publicdb", config=cfg, output_dir=tmp_path / "run", samples=pd.DataFrame())
    assert result["status"] == "blocked" and not result["delivery_allowed"]
    assert result["skip_reasons"] == ["remote_url_not_allowed:cohorts.0.clinical"]


def test_cohorts_only_load_samples_and_export_all_checksums(tmp_path):
    cohorts, paths = [], []
    for cohort in ("d", "v1", "v2"):
        expression, clinical = [tmp_path / f"{cohort}_{label}.tsv" for label in ("expression", "clinical")]
        expression.write_text("feature_id\tS0\nX\t4\n")
        clinical.write_text(f"sample_id\tsurvival_time\tevent\n{cohort}_00\t5\t1\n")
        cohorts.append(dict(cohort_id=cohort, counts=expression.name, clinical=clinical.name))
        paths.extend((expression, clinical))
    config = normalize_config(dict(modules={"publicdb": {"enabled": True}}, inputs={"validation_cohorts": cohorts}), tmp_path)
    assert load_samples(config).loc[0, "sample_id"] == "d_00"
    snapshot = tmp_path / "config_snapshot.yaml"
    import yaml
    snapshot.write_text(yaml.safe_dump(config))
    output_path = _write_input_checksums({"config_snapshot": str(snapshot)}, tmp_path / "inputs.tsv", checksum_max_bytes=1024)
    output = pd.read_table(output_path).set_index("path")
    for path in paths:
        assert output.loc[str(path), "sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()


def test_signature_uses_fixed_discovery_transform(benchmark):
    matrix, _ = benchmark
    opts = {"signature_genes": ["RISK", "OPPOSITE"], "signature_weights": [1, -1]}
    _, discovery, basis, reason = feature_score(matrix, None, "publicdb", opts)
    assert not reason
    _, validation, _, reason = feature_score(matrix * 2 + 3, None, "publicdb", opts, basis=basis)
    assert not reason
    np.testing.assert_allclose(validation, 2 * discovery + 2 * basis["center"]["RISK"] / basis["scale"]["RISK"])
