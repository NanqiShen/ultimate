"""Numerical and offline contracts for the direction 3C bulk workflows."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy import stats

from ultimate.bulk import _differential_stats, _normalize_matrix, _read_matrix
from ultimate.config import load_config
from ultimate.methylation_backend import dmrs, m_values, prepare_beta, read_annotation, region_summary
from ultimate.nonrna_inputs import remote_nonrna_key
from ultimate.nonrna_statistics import local_ora
from ultimate.preflight import run_preflight
from ultimate.proteomics_backend import finish_sensitivity, prepare_abundance, write_abundance_qc, write_protein_results
from ultimate.reproducibility import _write_input_checksums
from ultimate.wgcna_backend import encode_traits, module_statistics


def test_intensity_missingness_survives_read_normalization_and_welch(tmp_path):
    path = tmp_path / "protein.tsv"
    path.write_text("feature_id\tC1\tC2\tC3\tT1\tT2\tT3\np\t10\tNA\t0\t50\t30\t20\nq\t30\t50\t10\t40\t60\t20\n")
    data = _read_matrix(path, fill_missing=False)
    raw, logged, normalized, method = prepare_abundance(data, {"input_scale": "intensity", "normalization": "median_center"})
    assert np.isnan(normalized.loc["p", "C2"]) and np.isnan(normalized.loc["p", "C3"])
    assert np.isclose(logged.loc["p", "C1"], np.log2(10))
    assert method["zero_as_missing"]
    labels = pd.DataFrame({"sample_id": data.columns, "condition": ["control"] * 3 + ["treated"] * 3})
    result = _differential_stats(normalized, labels, {}, observed_only=True).set_index("feature_id")
    assert result.loc["p", "test_method"] == "not_estimable"
    assert np.isnan(result.loc["p", "pvalue"])
    assert result.loc["q", "test_method"] == "welch_t_observed"
    tables, figures = write_abundance_qc(raw, logged, normalized, {"control_cols": list(data.columns[:3]),
                                                                   "case_cols": list(data.columns[3:])}, method, tmp_path, tmp_path)
    missing = pd.read_table(tables["missingness_summary"]).set_index("feature_id")
    assert missing.loc["p", "missing_fraction"] == pytest.approx(1 / 3)
    assert missing.loc["p", "n_valid_control"] == 1
    assert all(Path(path).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n" for path in figures.values())
    assert np.isnan(_normalize_matrix("methylation", data).loc["p", "C2"])


def test_quantile_normalization_keeps_missing_mask():
    data = pd.DataFrame({"a": [1.0, np.nan, 3.0], "b": [3.0, 9.0, 6.0]})
    _, _, result, _ = prepare_abundance(data, {"input_scale": "log2", "normalization": "quantile"})
    pd.testing.assert_frame_equal(data.isna(), result.isna())
    assert result.loc[0, "a"] < result.loc[2, "a"]
    assert result.loc[0, "b"] < result.loc[2, "b"] < result.loc[1, "b"]


def test_mnar_diagnostic_and_significant_edges_from_observations(tmp_path):
    rng = np.random.default_rng(42)
    latent = np.arange(20, dtype=float)
    values = np.vstack([i + latent * .02 + rng.normal(0, .001, len(latent)) for i in range(20)])
    for i in range(16):
        values[i, :16 - i] = np.nan
    frame = pd.DataFrame(values, index=[f"p{i}" for i in range(20)])
    tables, _ = write_abundance_qc(frame, frame, frame, {"control_cols": list(range(10)), "case_cols": list(range(10, 20))},
                                   {"normalization": "none"}, tmp_path, tmp_path)
    diagnostic = pd.read_table(tables["proteomics_missingness_diagnostic"]).iloc[0]
    assert diagnostic.spearman_rho < -.95 and diagnostic.pvalue < 1e-6
    statistical = pd.DataFrame({"feature_id": frame.index, "log2FC": 0.0, "padj": 1.0})
    paths = write_protein_results(frame, statistical, {}, tmp_path)
    ppi = pd.read_table(paths["ppi_export"])
    assert len(ppi) > 0 and ppi["score"].eq(ppi["r"]).all() and ppi.padj.lt(.05).all()
    assert ppi.warning.str.contains("物理蛋白互作").all()


def test_imputation_sensitivity_flags_high_missing_post_imputation_hits(tmp_path):
    path = tmp_path / "sensitivity.tsv"
    pd.DataFrame({"logFC_observed": [1., 2., 3.], "logFC_imputed": [1., 2., 3.],
                  "padj_observed": [.02, .10, .3], "padj_imputed": [.02, .03, .04],
                  "imputed_fraction": [.25, .3, .15]}).to_csv(path, sep="\t", index=False)
    finish_sensitivity(path)
    result = pd.read_table(path)
    assert result.imputation_dependent_hit.tolist() == [False, True, False]
    assert result.significant_overlap_jaccard.iloc[0] == pytest.approx(1 / 3)


def test_beta_range_qc_m_values_and_observed_delta(tmp_path):
    beta = pd.DataFrame({"a": [0., np.nan, 0.2], "b": [1., .2, .4],
                         "c": [.4, .4, .6], "d": [.5, .6, .8]}, index=["p", "q", "r"])
    samples = pd.DataFrame({"sample_id": beta.columns, "condition": ["control"] * 2 + ["treated"] * 2})
    matrix, paths, _, reason = prepare_beta(beta, samples, "condition", {}, tmp_path, tmp_path)
    assert not reason
    pd.testing.assert_frame_equal(matrix, beta)
    assert np.isnan(m_values(beta).loc["q", "a"])
    assert m_values(beta).loc["p", "a"] == pytest.approx(np.log2(0.0001 / .9999))
    assert m_values(beta).loc["r", "c"] == pytest.approx(np.log2(.6 / .4))
    assert pd.read_table(paths["methylation_qc"]).iloc[0].missing_fraction == pytest.approx(1 / 3)
    stats_frame = _differential_stats(matrix, samples, {}, observed_only=True).set_index("feature_id")
    assert stats_frame.loc["r", "effect_size"] == pytest.approx(.4)
    bad = beta.copy()
    bad.iloc[0, 0] = 45
    _, paths, figures, reason = prepare_beta(bad, samples, "condition", {"out_of_range_policy": "filter"}, tmp_path, tmp_path)
    assert reason == "invalid_beta_range" and not figures
    assert pd.read_table(paths["methylation_qc"]).iloc[0].out_of_range_n == 1


def test_signed_dmr_windows_and_bh():
    frame = pd.DataFrame({"probe_id": list("abcdefg"), "chr": ["1"] * 3 + ["2"] * 4,
                          "pos": [1, 21, 100, 1, 21, 100, 5000], "P.Value": [.02] * 3 + [.06] * 4,
                          "m_value_delta": [1, 1, 1, -1, 1, -1, 1],
                          "beta_delta": [.1, .2, .3, -.3, .1, -.4, .2], "gene": list("ABCCCDE"),
                          "padj": [.04] * 3 + [.08] * 4, "relation_to_island": ["Island"] * 3 + ["Shore"] * 4})
    regions = dmrs(frame, max_gap=80).reset_index(drop=True)
    assert regions.region_id.tolist() == ["chr1:1-100", "chr2:1-100"]
    first = 2 * stats.norm.sf(np.sqrt(3) * stats.norm.isf(.02 / 2))
    second = 2 * stats.norm.sf(stats.norm.isf(.06 / 2) / np.sqrt(3))
    assert regions.pvalue.tolist() == pytest.approx([first, second])
    assert regions.padj.tolist() == pytest.approx([2 * first, second])
    assert regions.mean_beta_delta.tolist() == pytest.approx([.2, -.2])
    assert regions.consistent_direction_fraction.tolist() == pytest.approx([1., 2 / 3])
    summary = region_summary(frame)
    assert summary.query("category == 'Island' and direction == 'hyper'").n_dmp.iloc[0] == 3


def test_probe_annotation_validation_and_repro_paths(tmp_path):
    manifest = tmp_path / "probes.tsv"
    manifest.write_text("probe_id\tchr\tpos\tpayload\ncg1\tchr1\t121\tignore\ncg2\tchr1\t-3\tignore\ncg3\tchr1\t4.5\tignore\n")
    frame, reason = read_annotation(manifest)
    assert not reason and frame.to_dict("records") == [{"probe_id": "cg1", "chr": "1", "pos": 121}]
    config = tmp_path / "config.yaml"
    config.write_text("modules:\n  methylation: {enabled: true, probe_annotation: probes.tsv}\n")
    loaded = load_config(config).raw
    snapshot = tmp_path / "snapshot.yaml"
    snapshot.write_text(yaml.safe_dump(loaded))
    checks = _write_input_checksums({"config_snapshot": str(snapshot)}, tmp_path / "checks.tsv", checksum_max_bytes=1024)
    row = pd.read_table(checks).set_index("key").loc["modules.methylation.probe_annotation"]
    assert Path(row.path) == manifest
    assert row.checksum_status == "hashed" and row.sha256 == sha256(manifest.read_bytes()).hexdigest()


@pytest.mark.parametrize("module,field,url", [
    ("methylation", "probe_annotation", "https://example.invalid/probes.tsv"),
    ("proteomics", "input_matrix", "s3://unreachable/matrix.tsv"),
    ("wgcna", "samplesheet", "gs://unreachable/samples.tsv"),
    ("wgcna", "gmt_path", "ftp://example.invalid/genes.gmt"),
    ("proteomics", "matrix_path", "http://example.invalid/matrix.tsv"),
])
def test_preflight_blocks_all_remote_schemes(tmp_path, module, field, url):
    config = tmp_path / "config.yaml"
    config.write_text(f"modules:\n  {module}:\n    enabled: true\n    {field}: {url}\n")
    loaded = load_config(config).raw
    assert remote_nonrna_key(loaded, module) == field
    assert run_preflight(loaded, write=False)["status"] == f"blocked:remote_url_not_allowed:{field}"


def test_traits_member_metrics_and_gene_set_enrichment(tmp_path):
    sample_ids = list("abcdef")
    frame = pd.DataFrame({"condition": ["treated", "control"] * 3, "score": [2, 1, 3, 0, 4, .5],
                          "grade": ["high", "low", "high", "low", "mid", None],
                          "sample_id": sample_ids, "constant": "ignore"}, index=sample_ids)
    encoded, primary, audit = encode_traits(frame, {}, {"trait_levels": {"grade": ["low", "mid", "high"]}})
    assert primary == "condition" and encoded.condition.tolist() == [1, 0] * 3
    assert encoded.loc["a", "grade"] == 2 and np.isnan(encoded.loc["f", "grade"])
    assert audit.set_index("trait").loc["condition", "positive"] == "treated"
    assert "sample_id" not in encoded and "constant" not in encoded
    matrix = pd.DataFrame([encoded.score, encoded.score + .5, encoded.score - .5], index=["g1", "g2", "g3"])
    assignments, associations, hubs = module_statistics(matrix, pd.DataFrame({"feature_id": matrix.index, "module": "blue"}),
                                                        encoded[["score"]].rename(columns={"score": "blue"}), encoded, primary, 2)
    assert assignments.kME.tolist() == pytest.approx([1., 1., 1.])
    assert associations.set_index("trait").loc["grade", "n_samples"] == 5
    assert len(hubs) == 2 and hubs["rank"].tolist() == [1, 2]
    gmt = tmp_path / "test.gmt"
    gmt.write_text("TERM\ttest\tg1\tg2\tg3\n")
    result = local_ora({"resources": {"msigdb": str(gmt)}}, "wgcna", {"blue": matrix.index},
                       set(matrix.index) | {f"other{i}" for i in range(20)})
    assert result.loc[0, "pvalue"] == pytest.approx(stats.hypergeom.sf(2, 23, 3, 3))
    assert result.loc[0, "padj"] < .05


def test_nonrna_offline_check_accepts_inline_samples():
    config = {"samples": [{"sample_id": "S1", "condition": "treated"}],
              "modules": {"methylation": {"enabled": True, "input_matrix": "beta.tsv"}}}
    assert remote_nonrna_key(config, "methylation") == ""


@pytest.mark.parametrize("section,reason", [
    ({"modules": {"methylation": {"raw": {"matrix_path": "gs://unreachable/matrix.tsv"}}}}, "raw.matrix_path"),
    ({"samples": {"items": [{"sample_id": "S1", "input_path": "https://example.invalid/matrix.tsv"}]}},
     "samples.items.0.input_path"),
])
def test_nonrna_offline_check_rejects_raw_handoff_urls(section, reason):
    assert remote_nonrna_key(section, "methylation") == reason
