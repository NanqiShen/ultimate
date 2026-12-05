from __future__ import annotations

import hashlib
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

from ultimate import scrna_smoke
from ultimate.config import load_config
from ultimate.reproducibility import _write_input_checksums
from ultimate.runtime import apply_thread_budget, thread_budget
from ultimate.scrna_priors import load_local_prior, prior_location


def test_local_prior_resolution_and_repro_hashes(tmp_path, monkeypatch):
    monkeypatch.setenv("ULTIMATE_CACHE_ROOT", str(tmp_path / "cache"))
    progeny = tmp_path / "pathways.tsv"
    progeny.write_text("source\ttarget\tweight\tp_value\nMAPK\tDUSP6\t1.2\t0.01\n")
    module_prior = tmp_path / "tfs.csv"
    module_prior.write_text("source,target,weight\nSTAT3,SOCS3,-1\n")
    config_path = tmp_path / "project.yaml"
    config_path.write_text(yaml.safe_dump({
        "project": {"organism": "mouse"},
        "resources": {"progeny": "pathways.tsv", "collectri": "https://example.invalid/never"},
        "modules": {"scrna": {"enabled": True, "collectri_resource": "tfs.csv"}},
    }))
    config = load_config(config_path).raw
    assert config["resources"]["collectri"] == "https://example.invalid/never"
    assert prior_location(config, "progeny") == (str(progeny), "resource_local")
    assert prior_location(config, "collectri") == (str(module_prior), "module_local")
    assert load_local_prior(str(progeny)).weight.tolist() == [1.2]
    assert load_local_prior(str(module_prior)).weight.tolist() == [-1]
    with pytest.raises(ValueError, match="remote_url_not_allowed"):
        load_local_prior(config["resources"]["collectri"])

    snapshot = tmp_path / "config_snapshot.yaml"
    snapshot.write_text(yaml.safe_dump(config))
    checksums = _write_input_checksums({"config_snapshot": str(snapshot)}, tmp_path / "sha.tsv", checksum_max_bytes=1024)
    rows = pd.read_table(checksums).set_index("key")
    for key, path in {"resources.progeny": progeny, "modules.scrna.collectri_resource": module_prior}.items():
        assert rows.loc[key, "sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert "https://" not in checksums.read_text()
    assert prior_location({"project": {"organism": "mouse"}}, "progeny")[0].endswith("progeny_mouse_top500.tsv")


def test_activity_full_gene_real_and_curated_modes(tmp_path, monkeypatch):
    monkeypatch.setenv("ULTIMATE_CACHE_ROOT", str(tmp_path / "cache"))
    genes = pd.Index(["MKI67", "TOP2A", "PCNA", "TYMS", "MCM5", "other"])
    expression = pd.DataFrame([[1, 4, 2, 7, 1, 9], [2, 5, 3, 8, 1, 7]], index=["A", "B"], columns=genes)
    monkeypatch.setattr(scrna_smoke, "_cluster_expression_matrix", lambda *a, **k: expression)
    monkeypatch.setattr(scrna_smoke, "_package_version", lambda name: "2.2.0")
    monkeypatch.setattr(scrna_smoke.importlib.util, "find_spec", lambda name: object())
    calls = []

    def fit(expr, network, method, minimum, budget):
        calls.append((method, set(network.target), minimum))
        scores = pd.DataFrame(0.1, index=expr.index, columns=network.source.unique())
        adjusted = pd.DataFrame(0.02, index=expr.index, columns=scores.columns)
        return method, (scores, adjusted), ""

    monkeypatch.setattr(scrna_smoke, "_decoupler_fit", fit)
    kwargs = {"adata": SimpleNamespace(obs=pd.DataFrame()), "tables": tmp_path, "figures": tmp_path,
              "analysis_level": "validated_backend"}
    row, _ = scrna_smoke._run_functional_backend(**kwargs)
    assert row["status"] == "skipped"
    assert pd.read_table(tmp_path / "pathway_activity.tsv").prior_source.unique().tolist() == ["curated_fallback"]

    config = {"resources": {}}
    for kind, names in (("progeny", range(14)), ("collectri", ["TF1", "TF2"])):
        path = tmp_path / f"{kind}.tsv"
        pd.DataFrame([(str(n), g, -1.0) for n in names for g in genes],
                     columns=["source", "target", "weight"]).to_csv(path, sep="\t", index=False)
        config["resources"][kind] = str(path)
    row, _ = scrna_smoke._run_functional_backend(**kwargs, config=config)
    assert row["status"] == "ready"
    assert calls[-2:] == [("mlm", set(genes), 5), ("ulm", set(genes), 5)]
    status = pd.read_table(tmp_path / "functional_backend_status.tsv").iloc[0]
    assert status.n_pathways == 14 and status.n_tfs == 2 and status.decoupler_version == "2.2.0"
    assert pd.read_table(tmp_path / "tf_activity.tsv").p_adj.eq(0.02).all()
    assert (tmp_path / "tf_activity_heatmap.png").stat().st_size


@pytest.mark.parametrize(("organism", "expected"), [("human", "consensus"), ("mouse", "mouseconsensus")])
def test_liana_annotated_groups_full_gene_and_heatmap(tmp_path, monkeypatch, organism, expected):
    import sys
    import importlib.metadata

    ad = pytest.importorskip("anndata")
    data = ad.AnnData(np.ones((26, 6)), obs=pd.DataFrame(
        {"cell_type": ["T"] * 12 + ["B"] * 12 + ["unknown"] * 2}, index=[str(i) for i in range(26)],
    ))
    data.raw = data
    hvg = data[:, :2].copy()

    def rank(work, **kwargs):
        assert work.n_obs == 24 and work.raw.n_vars == 6
        assert kwargs["resource_name"] == expected and kwargs["n_perms"] == 5
        assert kwargs["n_jobs"] == 1 and kwargs["use_raw"] is True
        work.uns["liana_res"] = pd.DataFrame({
            "source": ["T", "B"], "target": ["B", "T"], "ligand_complex": ["L1", "L2"],
            "receptor_complex": ["R1", "R2"], "magnitude_rank": [0.8, 0.1],
        })

    monkeypatch.setattr(scrna_smoke.importlib.util, "find_spec", lambda name: object())
    monkeypatch.setattr(importlib.metadata, "version", lambda name: "1.10.0")
    monkeypatch.setitem(sys.modules, "liana", SimpleNamespace(
        rs=SimpleNamespace(show_resources=lambda: ["consensus", "mouseconsensus"]),
        mt=SimpleNamespace(rank_aggregate=rank),
    ))
    with apply_thread_budget(thread_budget({}, 1)):
        row, _ = scrna_smoke._run_liana_backend(
            adata=hvg, tables=tmp_path, figures=tmp_path, analysis_level="validated_backend", random_seed=7,
            config={"project": {"organism": organism}, "modules": {"scrna": {"liana_n_perms": 5}}},
        )
    assert row["status"] == "ready", row
    assert pd.read_table(tmp_path / "liana_interactions.tsv").magnitude_rank.tolist() == [0.1, 0.8]
    assert (tmp_path / "communication_network_heatmap.png").stat().st_size


def test_liana_reports_insufficient_gene_overlap(tmp_path):
    ad = pytest.importorskip("anndata")
    pytest.importorskip("liana")
    data = ad.AnnData(np.ones((24, 6)), obs=pd.DataFrame(
        {"cell_type": ["T"] * 12 + ["B"] * 12}, index=[str(i) for i in range(24)],
    ))
    row, _ = scrna_smoke._run_liana_backend(
        adata=data, tables=tmp_path, figures=tmp_path, analysis_level="validated_backend", random_seed=7,
    )
    assert row["status"] == "skipped"
    assert row["reason"] == "insufficient_gene_overlap"
    assert pd.read_table(tmp_path / "communication_backend_status.tsv").iloc[0].status == "skipped"
    assert (tmp_path / "communication_network_heatmap.png").stat().st_size


def test_communication_rejects_unannotated_and_small_groups():
    obs = pd.DataFrame({"cluster": ["1"] * 8 + ["2"] * 8})
    assert "annotation_required" in scrna_smoke._communication_groupby(SimpleNamespace(obs=obs))[1]
    obs["cell_type"] = obs.cluster
    assert "insufficient_cells_per_group" in scrna_smoke._communication_groupby(SimpleNamespace(obs=obs))[1]
