from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

h5py = pytest.importorskip("h5py")

from ultimate.config import dump_yaml
from ultimate.pipeline import run_pipeline_from_config


def _write_h5ad_fixture(tmp_path: Path) -> Path:
    path = tmp_path / "tumor_fixture.h5ad"
    string_dtype = h5py.string_dtype(encoding="utf-8")
    with h5py.File(path, "w") as handle:
        obs = handle.create_group("obs")
        obs.create_dataset("_index", data=np.array(["cell1", "cell2", "cell3", "cell4", "cell5"], dtype=object), dtype=string_dtype)
        cell_type = obs.create_group("cell_type")
        cell_type.create_dataset("categories", data=np.array(["Epithelial tumor", "T cell", "Myeloid", "CAF"], dtype=object), dtype=string_dtype)
        cell_type.create_dataset("codes", data=np.array([0, 1, 2, 3, 0], dtype="i4"))
        sample = obs.create_group("sample_id")
        sample.create_dataset("categories", data=np.array(["S1", "S2"], dtype=object), dtype=string_dtype)
        sample.create_dataset("codes", data=np.array([0, 0, 1, 1, 1], dtype="i4"))
        condition = obs.create_group("condition")
        condition.create_dataset("categories", data=np.array(["baseline", "treated"], dtype=object), dtype=string_dtype)
        condition.create_dataset("codes", data=np.array([0, 0, 1, 1, 1], dtype="i4"))
        var = handle.create_group("var")
        var.create_dataset("_index", data=np.array(["EPCAM", "PTPRC", "LYZ"], dtype=object), dtype=string_dtype)
        handle.create_dataset("X", data=np.ones((5, 3), dtype="f4"))
    return path


def _write_metadata_fixture(tmp_path: Path) -> Path:
    path = tmp_path / "tumor_metadata.tsv"
    path.write_text(
        "\n".join(
            [
                "cell_id\tsample_id\tcell_type\tcondition",
                "cell1\tS1\tEpithelial tumor\tbaseline",
                "cell2\tS1\tT cell\tbaseline",
                "cell3\tS2\tCAF\ttreated",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return path


def _write_config(tmp_path: Path, *, input_path: Path, key: str = "input_h5ad", output_name: str = "run", analysis_level: str | None = None) -> Path:
    module_cfg = {
        "enabled": True,
        "preset": "tumor",
        key: str(input_path),
        "raw": {"enabled": False, "input_type": "h5ad" if input_path.suffix == ".h5ad" else "metadata_table"},
    }
    if analysis_level:
        module_cfg["analysis_level"] = analysis_level
        module_cfg["validation_dataset"] = "unit test tumor_sc fixture"
    config_path = tmp_path / f"{output_name}.yaml"
    dump_yaml(
        {
            "project": {
                "name": f"tumor_sc_{output_name}",
                "organism": "human",
                "output_dir": str(tmp_path / output_name),
                "server_root": str(tmp_path),
                "run_mode": "interactive",
            },
            "samples": {"items": [{"sample_id": "S1", "condition": "validation", "input_path": str(input_path)}]},
            "modules": {"tumor_sc": module_cfg},
        },
        config_path,
    )
    return config_path


def test_tumor_sc_backend_generates_summary_outputs(tmp_path: Path) -> None:
    input_h5ad = _write_h5ad_fixture(tmp_path)
    config_path = _write_config(tmp_path, input_path=input_h5ad)

    manifest = run_pipeline_from_config(config_path)
    run_dir = Path(manifest["output_dir"])
    module = manifest["modules"][0]

    assert module["module"] == "tumor_sc"
    assert module["status"] == "complete_tumor_sc_summary_backend"
    assert module["backend_id"] == "tumor_sc.default.summary_handoff"
    assert module["analysis_level"] == "smoke_backend"
    assert module["delivery_allowed"] is False
    assert module["n_malignant_candidates"] == 2
    for key in (
        "malignant_cell_candidates",
        "cnv_inference_summary",
        "tme_composition",
        "immune_state_scores",
        "myeloid_state_scores",
        "caf_subtype_summary",
        "tumor_state_markers",
        "therapy_response_comparison",
    ):
        path = Path(module["artifacts"]["tables"][key])
        assert path.exists() and path.stat().st_size > 0, key
    assert Path(module["artifacts"]["figures"]["tme_composition"]).exists()
    assert Path(module["artifacts"]["figures"]["tumor_state_heatmap"]).exists()
    assert Path(module["artifacts"]["figures"]["malignant_candidate_summary"]).exists()
    assert Path(module["artifacts"]["objects"]["mvp_object"]).name == "tumor_sc_mvp_object.json"

    malignant = pd.read_csv(run_dir / "results" / "tables" / "tumor_sc" / "malignant_cell_candidates.tsv", sep="\t")
    assert malignant["malignant_candidate"].astype(bool).sum() == 2
    methods = (run_dir / "reports" / "tumor_sc" / "methods.md").read_text(encoding="utf-8")
    assert "analysis_level" in methods
    assert "malignant calling 不能只靠一个 marker" in methods


def test_tumor_sc_backend_reads_metadata_table(tmp_path: Path) -> None:
    table = _write_metadata_fixture(tmp_path)
    config_path = _write_config(tmp_path, input_path=table, key="metadata_table", output_name="table")

    manifest = run_pipeline_from_config(config_path)
    module = manifest["modules"][0]

    assert module["status"] == "complete_tumor_sc_summary_backend"
    assert module["n_cells"] == 3
    assert module["n_malignant_candidates"] == 1


def test_tumor_sc_backend_validated_fixture_is_evidence_not_delivery(tmp_path: Path) -> None:
    input_h5ad = _write_h5ad_fixture(tmp_path)
    config_path = _write_config(tmp_path, input_path=input_h5ad, output_name="validated", analysis_level="validated_backend")

    manifest = run_pipeline_from_config(config_path)
    module = manifest["modules"][0]

    assert module["analysis_level"] == "validated_backend"
    assert module["validation_evidence_allowed"] is True
    assert module["delivery_allowed"] is False
    assert module["non_delivery_reason"] == "validation_evidence_only_not_customer_delivery"


def test_tumor_sc_backend_missing_input_is_non_deliverable(tmp_path: Path) -> None:
    config_path = _write_config(tmp_path, input_path=tmp_path / "missing.h5ad", output_name="missing")

    manifest = run_pipeline_from_config(config_path)
    run_dir = Path(manifest["output_dir"])
    module = manifest["modules"][0]

    assert module["status"] == "partial:tumor_sc_inputs_missing"
    assert module["analysis_level"] == "smoke_backend"
    assert module["delivery_allowed"] is False
    assert module["validation_evidence_allowed"] is False
    assert module["skip_reasons"]
    qc_manifest = json.loads((run_dir / "results" / "tables" / "tumor_sc" / "module_qc_manifest.json").read_text(encoding="utf-8"))
    assert qc_manifest["delivery_allowed"] is False
    assert qc_manifest["skip_reasons"]


def test_tumor_sc_cnv_opt_in_and_gate_blocks_normalized_matrix(tmp_path: Path) -> None:
    from ultimate.tumor_sc_backend import _copykat_enabled, _infercnv_enabled, _run_infercnv_backend

    assert _copykat_enabled({}, {}) is False
    assert _infercnv_enabled({}, {}) is False
    assert _infercnv_enabled({}, {"run_infercnv": True}) is True
    assert _infercnv_enabled({}, {"backends": {"scrna.tumor.infercnv": True}}) is True

    tables = tmp_path / "tables"
    figures = tmp_path / "figures"
    objects = tmp_path / "objects"
    logs = tmp_path / "logs"

    # Opt-in disabled -> skipped without running R
    row_skip, _ = _run_infercnv_backend(
        config={"project": {"organism": "human"}, "modules": {"tumor_sc": {}}},
        data={"matrix": pd.DataFrame({"c1": [1, 2], "c2": [3, 4]}, index=["EPCAM", "KRT8"])},
        tables_dir=tables,
        figures_dir=figures,
        objects_dir=objects,
        logs_dir=logs,
        analysis_level="smoke_backend",
    )
    assert row_skip["status"] == "skipped"
    assert row_skip["reason"] == "infercnv_not_enabled"

    # Normalized float matrix -> blocked by integer count gate
    row_blk, artifacts_blk = _run_infercnv_backend(
        config={"project": {"organism": "human"}, "modules": {"tumor_sc": {"run_infercnv": True}}},
        data={"matrix": pd.DataFrame({"c1": [0.42, 1.35], "c2": [0.91, 2.11]}, index=["EPCAM", "KRT8"])},
        tables_dir=tables,
        figures_dir=figures,
        objects_dir=objects,
        logs_dir=logs,
        analysis_level="smoke_backend",
    )
    assert row_blk["status"] == "blocked"
    assert row_blk["reason"].startswith("non_integer_values:")
    status_df = pd.read_csv(artifacts_blk["infercnv_backend_status"], sep="\t")
    assert status_df.iloc[0]["status"] == "blocked"


def test_tumor_sc_pipeline_loads_h5ad_counts_and_runs_mocked_cnv_backends(tmp_path: Path, monkeypatch) -> None:
    path = tmp_path / "tumor_raw.h5ad"
    string_dtype = h5py.string_dtype(encoding="utf-8")
    with h5py.File(path, "w") as handle:
        obs = handle.create_group("obs")
        cell_ids = ["c1", "c2", "c3", "c4", "c5", "c6"]
        obs.create_dataset("_index", data=np.array(cell_ids, dtype=object), dtype=string_dtype)
        ct = obs.create_group("cell_type")
        ct.create_dataset("categories", data=np.array(["Epithelial tumor", "T cell", "Myeloid"], dtype=object), dtype=string_dtype)
        ct.create_dataset("codes", data=np.array([0, 0, 1, 1, 2, 2], dtype="i4"))
        smp = obs.create_group("sample_id")
        smp.create_dataset("categories", data=np.array(["S1", "S2"], dtype=object), dtype=string_dtype)
        smp.create_dataset("codes", data=np.array([0, 0, 0, 1, 1, 1], dtype="i4"))
        cnd = obs.create_group("condition")
        cnd.create_dataset("categories", data=np.array(["baseline", "treated"], dtype=object), dtype=string_dtype)
        cnd.create_dataset("codes", data=np.array([0, 0, 0, 1, 1, 1], dtype="i4"))
        var = handle.create_group("var")
        var.attrs["_index"] = "gene"
        var.create_dataset("gene", data=np.array(["EPCAM", "KRT8", "PTPRC", "LYZ"], dtype=object), dtype=string_dtype)
        var.create_dataset("Chromosome.Name", data=np.array(["2", "12", "1", "12"], dtype=object), dtype=string_dtype)
        var.create_dataset("Gene.Start..bp.", data=np.array([47596287, 53290975, 198608098, 69742121], dtype="i4"))
        var.create_dataset("Gene.End..bp.", data=np.array([47614167, 53298863, 198726605, 69748013], dtype="i4"))
        counts = np.array(
            [
                [12, 8, 0, 0],
                [10, 9, 1, 0],
                [0, 0, 14, 1],
                [1, 0, 11, 0],
                [0, 1, 3, 15],
                [0, 0, 2, 13],
            ],
            dtype="i4",
        )
        handle.create_dataset("X", data=counts)

    recorded_cmds = tmp_path / "rscript_calls.jsonl"
    fake_r = tmp_path / "fake_Rscript.py"
    fake_r.write_text(
        f"""#!/usr/bin/env python3
import json
import sys
from pathlib import Path

args = sys.argv[1:]
if "-e" in args:
    raise SystemExit(0)
script = Path(args[0]).name
out_dir = Path(args[args.index("--output-dir") + 1])
out_dir.mkdir(parents=True, exist_ok=True)
with open({str(recorded_cmds)!r}, "a", encoding="utf-8") as handle:
    handle.write(json.dumps({{"script": script, "args": args}}) + "\\n")
if script == "tumor_cnv_copykat.R":
    (out_dir / "copykat_predictions.tsv").write_text("cell.names\\tcopykat.pred\\nc1\\taneuploid\\n", encoding="utf-8")
    (out_dir / "copykat_cna_preview.tsv").write_text("chrom\\tchrompos\\tc1\\n1\\t100\\t0.1\\n", encoding="utf-8")
    (out_dir / "copykat_versions.tsv").write_text("package\\tversion\\ncopykat\\t1.1.0\\n", encoding="utf-8")
    (out_dir / "copykat_backend_manifest.json").write_text(json.dumps({{"status": "ready"}}), encoding="utf-8")
elif script == "tumor_cnv_infercnv.R":
    (out_dir / "infercnv_cell_cnv_summary.tsv").write_text("cell_id\\tcell_type\\tcnv_score\\nc1\\tEpithelial tumor\\t0.25\\n", encoding="utf-8")
    (out_dir / "infercnv_gene_summary.tsv").write_text("gene\\tchr\\tmean_residual\\nEPCAM\\tchr2\\t0.2\\n", encoding="utf-8")
    (out_dir / "infercnv_versions.tsv").write_text("package\\tversion\\ninfercnv\\t1.22.0\\n", encoding="utf-8")
    (out_dir / "infercnv_backend_manifest.json").write_text(json.dumps({{"status": "ready"}}), encoding="utf-8")
    (out_dir / "infercnv_heatmap.png").write_bytes(b"PNG")
else:
    raise SystemExit(2)
""",
        encoding="utf-8",
    )
    fake_r.chmod(0o755)
    monkeypatch.setenv("ULTIMATE_R_ENV_TUMOR_SC", str(fake_r))

    cfg = tmp_path / "tumor_cnv.yaml"
    dump_yaml(
        {
            "project": {
                "name": "tumor_sc_cnv",
                "organism": "human",
                "output_dir": str(tmp_path / "run_cnv"),
                "server_root": str(tmp_path),
                "run_mode": "interactive",
            },
            "runtime": {"threads": 3},
            "samples": {"items": [{"sample_id": "S1", "condition": "baseline", "input_path": str(path)}]},
            "modules": {
                "tumor_sc": {
                    "enabled": True,
                    "preset": "tumor",
                    "analysis_level": "validated_backend",
                    "validation_dataset": "pytest raw h5ad CNV fixture",
                    "input_h5ad": str(path),
                    "raw": {"enabled": False, "input_type": "h5ad"},
                    "run_copykat": True,
                    "run_infercnv": True,
                }
            },
        },
        cfg,
    )

    manifest = run_pipeline_from_config(cfg)
    module = manifest["modules"][0]
    tables = module["artifacts"]["tables"]
    figures = module["artifacts"]["figures"]

    copykat_status = pd.read_csv(tables["copykat_backend_status"], sep="\t")
    infercnv_status = pd.read_csv(tables["infercnv_backend_status"], sep="\t")
    assert copykat_status.iloc[0]["status"] == "ready"
    assert int(copykat_status.iloc[0]["ncores"]) == 3
    assert infercnv_status.iloc[0]["status"] == "ready"
    assert int(infercnv_status.iloc[0]["ncores"]) == 3
    assert Path(tables["copykat_predictions"]).is_file()
    assert Path(tables["infercnv_cell_cnv_summary"]).is_file()
    assert Path(figures["infercnv_heatmap"]).is_file()
    counts_header = (Path(manifest["output_dir"]) / "results" / "tables" / "tumor_sc" / "copykat_input_counts.tsv").read_text(encoding="utf-8")
    assert "EPCAM\t" in counts_header and "gene_0" not in counts_header

    calls = [json.loads(line) for line in recorded_cmds.read_text(encoding="utf-8").splitlines() if line.strip()]
    by_script = {call["script"]: call["args"] for call in calls}
    assert by_script["tumor_cnv_copykat.R"][by_script["tumor_cnv_copykat.R"].index("--ncores") + 1] == "3"
    assert by_script["tumor_cnv_infercnv.R"][by_script["tumor_cnv_infercnv.R"].index("--ncores") + 1] == "3"
    assert "--ref-groups" in by_script["tumor_cnv_infercnv.R"]
    assert by_script["tumor_cnv_infercnv.R"][by_script["tumor_cnv_infercnv.R"].index("--ref-groups") + 1] == "Myeloid,T cell"
    assert "--gene-order" in by_script["tumor_cnv_infercnv.R"]
