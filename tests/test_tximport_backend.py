from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from ultimate.cli import main
from ultimate.rnaseq_de_backend import run_rnaseq_de_backend
from ultimate.tximport_backend import run_salmon_tximport


def _write_quant_and_gtf(tmp_path: Path) -> tuple[Path, Path, Path]:
    quant_dir = tmp_path / "quant"
    for sample, scale in (("CTRL_1", 10), ("CTRL_2", 12), ("TRT_1", 30), ("TRT_2", 34)):
        sdir = quant_dir / sample
        sdir.mkdir(parents=True, exist_ok=True)
        (sdir / "quant.sf").write_text(
            "\n".join(
                [
                    "Name\tLength\tEffectiveLength\tTPM\tNumReads",
                    f"TX1\t1000\t800\t{scale * 1.0:.2f}\t{scale * 4}",
                    f"TX2\t1200\t950\t{scale * 0.5:.2f}\t{scale * 2}",
                    f"TX3\t900\t700\t{scale * 2.0:.2f}\t{scale * 8}",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(
        "\n".join(
            [
                'chr1\tsource\texon\t1\t1000\t.\t+\t.\tgene_id "ENSG1"; transcript_id "TX1"; gene_name "GENE1";',
                'chr1\tsource\texon\t1\t1200\t.\t+\t.\tgene_id "ENSG1"; transcript_id "TX2"; gene_name "GENE1";',
                'chr2\tsource\texon\t1\t900\t.\t-\t.\tgene_id "ENSG2"; transcript_id "TX3"; gene_name "GENE2";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "\n".join(
            [
                "sample_id\tcondition",
                "CTRL_1\tcontrol",
                "CTRL_2\tcontrol",
                "TRT_1\ttreated",
                "TRT_2\ttreated",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return quant_dir, gtf, samples


def _write_fake_tximport_and_de_rscript(tmp_path: Path, recorded_de_args: Path) -> Path:
    fake_r = tmp_path / "fake_Rscript.py"
    fake_r.write_text(
        f"""#!/usr/bin/env python3
import json
import sys
from pathlib import Path

args = sys.argv[1:]
if "-e" in args:
    print("DESeq2\\t1.46.0")
    print("edgeR\\t4.4.0")
    print("tximport\\t1.34.0")
    print("jsonlite\\t1.9.1")
    raise SystemExit(0)

script = Path(args[0]).name
if script == "salmon_tximport.R":
    out_dir = Path(args[args.index("--output-dir") + 1])
    out_dir.mkdir(parents=True, exist_ok=True)
    counts = out_dir / "counts_gene.tsv"
    counts.write_text("feature_id\\tCTRL_1\\tCTRL_2\\tTRT_1\\tTRT_2\\nGENE1\\t60\\t72\\t180\\t204\\nGENE2\\t80\\t96\\t240\\t272\\n", encoding="utf-8")
    (out_dir / "counts_gene_raw.tsv").write_text(counts.read_text(encoding="utf-8"), encoding="utf-8")
    (out_dir / "tpm_gene.tsv").write_text(counts.read_text(encoding="utf-8"), encoding="utf-8")
    (out_dir / "length_gene.tsv").write_text("feature_id\\tCTRL_1\\tCTRL_2\\tTRT_1\\tTRT_2\\nGENE1\\t900\\t900\\t900\\t900\\n", encoding="utf-8")
    (out_dir / "tx2gene.tsv").write_text("TXNAME\\tGENEID\\nTX1\\tGENE1\\nTX2\\tGENE1\\nTX3\\tGENE2\\n", encoding="utf-8")
    (out_dir / "tximport_versions.tsv").write_text("package\\tversion\\ntximport\\t1.34.0\\n", encoding="utf-8")
    rds = out_dir / "tximport_object.rds"
    rds.write_text("rds", encoding="utf-8")
    manifest = {{
        "backend_id": "rnaseq.upstream.salmon_tximport",
        "status": "ready",
        "n_samples": 4,
        "n_genes": 2,
        "artifacts": {{
            "counts_gene": str(counts),
            "tximport_rds": str(rds),
        }},
    }}
    (out_dir / "tximport_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    raise SystemExit(0)

if script == "rnaseq_de_backend.R":
    Path({str(recorded_de_args)!r}).write_text(json.dumps(args), encoding="utf-8")
    tables = Path(args[args.index("--tables-dir") + 1])
    figures = Path(args[args.index("--figures-dir") + 1])
    objects = Path(args[args.index("--objects-dir") + 1])
    for d in (tables, figures, objects):
        d.mkdir(parents=True, exist_ok=True)
    de_tsv = "feature_id\\tlog2FoldChange\\tpvalue\\tpadj\\nGENE1\\t1.8\\t0.001\\t0.005\\nGENE2\\t1.6\\t0.002\\t0.006\\n"
    (tables / "de_results.tsv").write_text(de_tsv, encoding="utf-8")
    (tables / "deseq2_edgeR_de_results.tsv").write_text(de_tsv, encoding="utf-8")
    (tables / "de_backend_status.tsv").write_text("backend_id\\tstatus\\tbackend_method\\nrnaseq.de.deseq2_edger\\tready\\tDESeq2_tximport\\n", encoding="utf-8")
    (tables / "de_backend_versions.tsv").write_text("package\\tversion\\nDESeq2\\t1.46.0\\ntximport\\t1.34.0\\n", encoding="utf-8")
    (tables / "de_backend_manifest.json").write_text(json.dumps({{"backend_id": "rnaseq.de.deseq2_edger", "status": "ready", "backend_method": "DESeq2_tximport"}}), encoding="utf-8")
    (figures / "deseq2_edgeR_volcano.png").write_bytes(b"PNG")
    (figures / "deseq2_edgeR_top_gene_heatmap.png").write_bytes(b"PNG")
    (objects / "rnaseq_de_backend.rds").write_text("rds", encoding="utf-8")
    raise SystemExit(0)

raise SystemExit(2)
""",
        encoding="utf-8",
    )
    fake_r.chmod(0o755)
    return fake_r


def test_salmon_tximport_skips_when_inputs_or_rscript_missing(tmp_path: Path) -> None:
    out_missing_dir = tmp_path / "tx_missing"
    res1 = run_salmon_tximport(output_dir=out_missing_dir, quant_dir=tmp_path / "absent")
    assert res1["status"] == "skipped"
    assert res1["skip_reason"].startswith("missing_quant_dir:")
    assert Path(res1["manifest_path"]).is_file()

    quant_dir, gtf, _ = _write_quant_and_gtf(tmp_path)
    res2 = run_salmon_tximport(output_dir=tmp_path / "tx_no_map", quant_dir=quant_dir)
    assert res2["status"] == "skipped"
    assert res2["skip_reason"] == "missing_tx2gene_or_gtf"

    res3 = run_salmon_tximport(
        output_dir=tmp_path / "tx_no_r",
        quant_dir=quant_dir,
        gtf=gtf,
        rscript=tmp_path / "absent_Rscript",
    )
    assert res3["status"] == "skipped"
    assert res3["skip_reason"] == "dependency_missing:Rscript"


def test_salmon_tximport_cli_ready_with_fake_rscript(tmp_path: Path) -> None:
    quant_dir, gtf, _ = _write_quant_and_gtf(tmp_path)
    recorded = tmp_path / "de_args.json"
    fake_r = _write_fake_tximport_and_de_rscript(tmp_path, recorded)
    out_dir = tmp_path / "tx_cli_out"

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "tximport-salmon",
            "--output-dir",
            str(out_dir),
            "--quant-dir",
            str(quant_dir),
            "--gtf",
            str(gtf),
            "--rscript",
            str(fake_r),
        ],
    )
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["status"] == "ready"
    assert payload["backend_id"] == "rnaseq.upstream.salmon_tximport"
    assert (out_dir / "counts_gene.tsv").is_file()
    assert (out_dir / "tximport_object.rds").is_file()
    assert (out_dir / "tximport_manifest.json").is_file()


def test_rnaseq_de_backend_runs_tximport_and_passes_tximport_rds(tmp_path: Path) -> None:
    quant_dir, gtf, samples = _write_quant_and_gtf(tmp_path)
    recorded = tmp_path / "de_args.json"
    fake_r = _write_fake_tximport_and_de_rscript(tmp_path, recorded)

    res = run_rnaseq_de_backend(
        counts_path=None,
        samplesheet_path=samples,
        tables_dir=tmp_path / "tables",
        figures_dir=tmp_path / "figures",
        objects_dir=tmp_path / "objects",
        design={"condition_column": "condition", "control": "control", "case": "treated"},
        analysis_level="validated_backend",
        module_cfg={
            "salmon_quant_dir": str(quant_dir),
            "gtf": str(gtf),
            "rscript": str(fake_r),
        },
    )
    assert res["status"] == "ready", res
    assert "counts_gene" in res["artifacts"]
    assert "tximport_rds" in res["artifacts"]
    assert "tximport_manifest" in res["artifacts"]
    de_args = json.loads(recorded.read_text(encoding="utf-8"))
    assert "--tximport-rds" in de_args
    assert de_args[de_args.index("--tximport-rds") + 1] == res["artifacts"]["tximport_rds"]


def test_rnaseq_pipeline_from_salmon_quant_dir_runs_tximport_before_de(tmp_path: Path, monkeypatch) -> None:
    from ultimate.config import dump_yaml
    from ultimate.pipeline import run_pipeline_from_config

    quant_dir, gtf, samples = _write_quant_and_gtf(tmp_path)
    recorded = tmp_path / "de_args_pipe.json"
    fake_r = _write_fake_tximport_and_de_rscript(tmp_path, recorded)
    monkeypatch.setenv("ULTIMATE_R_ENV_RNASEQ", str(fake_r))

    cfg = tmp_path / "rnaseq_tximport.yaml"
    dump_yaml(
        {
            "project": {
                "name": "rnaseq_tximport_pipe",
                "organism": "human",
                "output_dir": str(tmp_path / "pipe_out"),
                "run_mode": "interactive",
            },
            "samples": {"samplesheet": str(samples)},
            "design": {"condition_column": "condition", "control": "control", "case": "treated"},
            "modules": {
                "rnaseq": {
                    "enabled": True,
                    "analysis_level": "validated_backend",
                    "public_dataset": True,
                    "preset": "publication",
                    "samplesheet": str(samples),
                    "salmon_quant_dir": str(quant_dir),
                    "gtf": str(gtf),
                    "backends": {"de": "deseq2_edger"},
                    "raw": {"enabled": False, "input_type": "counts"},
                }
            },
        },
        cfg,
    )

    manifest = run_pipeline_from_config(cfg)
    mod = manifest["modules"][0]
    assert mod["analysis_level"] == "validated_backend"
    assert mod["rnaseq_de_backend"]["status"] == "ready"
    assert "counts_gene" in mod["artifacts"]["tables"]
    assert "tximport_rds" in mod["artifacts"]["objects"]
    de_args = json.loads(recorded.read_text(encoding="utf-8"))
    assert "--tximport-rds" in de_args
