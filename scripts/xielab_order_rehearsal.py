"""Run internal, non-patient order rehearsals and verify the analysis backends."""
from __future__ import annotations

import argparse
import base64
import csv
import io
import json
import os
import subprocess
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path

import yaml


def read_json(path):
    return json.loads(path.read_text())


def status_row(path):
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def tumor_fixture(out, rscript):
    import anndata as ad
    import numpy as np
    import pandas as pd

    genes_file = out / "genes.tsv"
    subprocess.run(
        [str(rscript), "-e", """
data(sysdata, package="copykat")
a <- subset(full.anno, chromosome_name %in% as.character(1:22) & nzchar(hgnc_symbol))
a <- a[!duplicated(a$hgnc_symbol), ]
write.table(a, commandArgs(TRUE)[1], sep="\t", row.names=FALSE, quote=FALSE)
""", str(genes_file)],
        check=True,
    )
    genes = pd.read_csv(genes_file, sep="\t").dropna(subset=["hgnc_symbol"])
    genes = genes.set_index("hgnc_symbol").rename(columns={
        "chromosome_name": "chromosome", "start_position": "start", "end_position": "end",
    })[["chromosome", "start", "end"]]
    genes["chromosome"] = "chr" + genes["chromosome"].astype(str)
    rng = np.random.default_rng(42)
    means = rng.lognormal(0.7, 1.0, len(genes))
    factors = np.ones((160, len(genes)))
    factors[60:110, genes.chromosome.isin(["chr1", "chr7", "chr8", "chr12"])] = 3
    factors[110:, genes.chromosome.isin(["chr10", "chr16", "chr19", "chr22"])] = 0.25
    counts = rng.poisson(factors * means).astype("int32")
    obs = pd.DataFrame({"cell_type": ["T cell"] * 60 + ["synthetic tumor"] * 100,
                        "batch": ["batch_a", "batch_b"] * 80},
                       index=[f"synthetic_{i:03}" for i in range(160)])
    adata = ad.AnnData(counts, obs=obs, var=genes)
    integer = out / "synthetic_integer.h5ad"
    adata.write_h5ad(integer)
    floating = out / "synthetic_fractional.h5ad"
    adata.X = counts.astype("float32") + 0.25
    adata.write_h5ad(floating)
    return integer, floating


def config_for(module, out, level, settings, samples, resources):
    return {
        "project": {"name": f"内部演练 {module}", "organism": "human", "output_dir": str(out)},
        "design": {"condition_column": "condition", "control": "control", "case": "treated"},
        "samples": samples,
        "resources": resources,
        "modules": {module: {"enabled": True, "analysis_level": level, **settings}},
        "report": {"embed_images": True},
    }


def verify_backend(module, run):
    artifacts = read_json(run / "run_manifest.json")["modules"][0]["artifacts"]
    tables = {key: Path(value) for key, value in artifacts["tables"].items()}
    if module == "rnaseq":
        assert read_json(tables["tximport_manifest"])["status"] == "ready"
        counts = tables["counts_gene"]
        rds = Path(artifacts["objects"]["tximport_rds"])
        assert counts.name == "counts_gene.tsv" and counts.stat().st_size > 0
        assert rds.name == "tximport_object.rds" and rds.stat().st_size > 0
        de = status_row(tables["de_backend_status"])
        assert de["status"] == "ready" and de["backend_method"] == "DESeq2_tximport", de
        enrichment = status_row(tables["enrichment_backend_status"])
        assert enrichment["status"] == "ready", enrichment
        assert "fgsea" in str(enrichment).lower(), enrichment
    else:
        for tool in ("copykat", "infercnv"):
            row = status_row(tables[f"{tool}_backend_status"])
            assert row["status"] == "ready", row
        heatmap = Path(artifacts["figures"]["infercnv_heatmap"])
        assert heatmap.name == "infercnv_heatmap.png" and heatmap.stat().st_size > 0


def verify_report(path):
    from PIL import Image

    class ReportParser(HTMLParser):
        images = []

        def handle_starttag(self, tag, attrs):
            if tag == "img":
                self.images.append(dict(attrs)["src"])

    parser = ReportParser()
    html = path.read_text()
    for section in ('lang="zh-CN"', "执行摘要", "Top 10", "已知限制", "解释边界"):
        assert section in html, (path, section)
    for prefix in ("/dshare/", "/Users/", "/tmp/", "/private/", "/shared/", "/home/"):
        assert prefix not in html, (path, prefix)
    parser.feed(html)
    assert parser.images, path
    for src in parser.images:
        header, payload = src.split(",", 1)
        assert header == "data:image/png;base64", header
        with Image.open(io.BytesIO(base64.b64decode(payload, validate=True))) as image:
            image.verify()
    print(f"{path}: {len(parser.images)} embedded PNGs verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--regression", choices=("rnaseq", "tumor_sc"))
    parser.add_argument("--cell-line-input", type=Path, help="Public scMixology 10x integer-count H5AD")
    parser.add_argument("--module", choices=("rnaseq", "tumor_sc"), help="Rehearse only this order")

    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    runtime = Path(os.environ["ULTIMATE_RUNTIME_ROOT"])
    env = Path(os.environ["ULTIMATE_ENV_ROOT"])
    checkout = Path(__file__).resolve().parents[1]
    threads = os.environ.get("SLURM_CPUS_PER_TASK", "4")
    assert os.environ.get("SLURM_JOB_ID"), "Use Slurm for backend workloads"

    def cli(*command, log, expected=0):
        with (out / f"{log}.log").open("w") as handle, (out / f"{log}.err").open("w") as errors:
            proc = subprocess.run([str(python), "-m", "ultimate.cli", *map(str, command)],
                                  stdout=handle, stderr=errors)
        assert (proc.returncode == 0) == (expected == 0), (command, proc.returncode, log)

    python = env / "ultimate-core/bin/python"
    if not args.regression:
        cli("prepare-intake", "--root", checkout, "--output-dir", out / "intake", log="intake")
    selected = args.regression or args.module
    for module in (selected,) if selected else ("rnaseq", "tumor_sc"):
        python = env / ("ultimate-core" if module == "rnaseq" else "ultimate-scrna") / "bin/python"
        if module == "rnaseq":
            fixture = runtime / "validations/tximport_real/multi_isoform_e2e"
            settings = {
                "salmon_quant_dir": str(fixture / "quant"), "gtf": str(fixture / "multi_isoform.gtf"),
                "samplesheet": str(fixture / "samples.tsv"), "preset": "publication",
                "backends": {"de": "deseq2_edger"},
                "raw": {"enabled": False, "input_type": "counts"},
            }
            samples = {"samplesheet": settings["samplesheet"]}
            resources = {"msigdb": str(runtime / "cache/public_data/msigdb/h.all.v7.5.1.symbols.gmt")}
        else:
            rscript = env / "ultimate-scrna-r/bin/Rscript"
            integer, floating = tumor_fixture(out, rscript)
            tumor_input = args.cell_line_input.resolve() if args.cell_line_input else integer
            if not tumor_input.is_file():
                raise FileNotFoundError(tumor_input)
            settings = {
                "input_h5ad": str(tumor_input), "run_copykat": True, "run_infercnv": True,
                "cnv_max_cells": 300 if args.cell_line_input else 160, "cnv_max_genes": 20000, "preset": "tumor",
                "infercnv_ref_groups": "H1975" if args.cell_line_input else "T cell",
                "raw": {"enabled": False, "input_type": "h5ad"},
            }
            samples = {"items": [{"sample_id": "synthetic", "condition": "control", "input_path": str(tumor_input)}]}
            resources = {}

        def write_config(name, level):
            path = out / f"{name}.yaml"
            config = config_for(module, out / name, level, settings, samples, resources)
            path.write_text(yaml.safe_dump(config, allow_unicode=True))
            return path

        level = "validated_backend" if module == "rnaseq" or args.cell_line_input else "smoke_backend"
        name = f"{module}_{level}"
        config = write_config(name, level)
        cli("run", "--config", config, "--threads", threads, log=name)
        run = out / name
        verify_backend(module, run)
        manifest = read_json(run / "run_manifest.json")
        assert manifest["delivery_allowed"] is False
        cli("delivery-check", "--run-dir", run, expected=1, log=f"{name}_delivery")
        assert read_json(out / f"{name}_delivery.log")["delivery_allowed"] is False

        if module == "tumor_sc":
            settings["input_h5ad"] = str(floating)
            samples["items"][0]["input_path"] = str(floating)
            negative = out / "tumor_fractional"
            config = write_config(negative.name, "smoke_backend")
            cli("run", "--config", config, "--threads", threads, log=negative.name)
            tables = negative / "results/tables/tumor_sc"
            for tool in ("copykat", "infercnv"):
                row = status_row(tables / f"{tool}_backend_status.tsv")
                assert row["status"] == "blocked" and row["reason"].startswith("non_integer_values:"), row
            settings["input_h5ad"] = str(tumor_input)
            samples["items"][0]["input_path"] = str(tumor_input)
        if args.regression:
            continue

        name = f"{module}_production"
        config = write_config(name, "production_backend")
        request = out / f"{name}_request.yaml"
        request.write_text(yaml.safe_dump({
            "scope": "internal_rehearsal", "module": module,
            "objective": "非患者基准数据的内部流程验收", "customer_delivery": False,
            "source": "scMixology public cultured cell lines" if module == "tumor_sc" and args.cell_line_input else "synthetic benchmark",
        }, allow_unicode=True))
        cli("prepare-job", "--config", config, "--root", out, "--job-id", name,
            "--analysis-request", request, log=f"{name}_prepare")
        job = read_json(out / f"{name}_prepare.log")
        config = Path(job["config_path"])
        run = Path(job["directories"]["runs"]) / name
        cli("preflight", "--config", config, log=f"{name}_preflight")
        assert read_json(out / f"{name}_preflight.log")["status"].startswith("ready")
        cli("run", "--config", config, "--threads", threads, expected=1, log=f"{name}_denied")
        assert "approval" in (out / f"{name}_denied.err").read_text().lower()
        assert not (run / "run_manifest.json").exists()
        approval = Path(job["approval_template"])
        approval.write_text(json.dumps({
            "approved": True, "approved_by": "internal-order-rehearsal",
            "approved_at": datetime.now(timezone.utc).isoformat(), "project_id": name,
            "input_path": str(config), "output_dir": str(run),
            "delivery_scope": "internal_rehearsal", "reason": "非患者基准数据内部演练",
        }, ensure_ascii=False))
        if module == "tumor_sc" and not args.cell_line_input:
            cli("run", "--config", config, "--threads", threads, log=name)
            denied = read_json(run / "run_manifest.json")
            assert denied["delivery_allowed"] is False
            assert "demo inputs cannot be labeled as production_backend" in str(denied)
            cli("delivery-check", "--run-dir", run, expected=1, log=f"{name}_delivery")
            continue
        cli("run", "--config", config, "--threads", threads, log=name)
        verify_backend(module, run)
        package = Path(job["directories"]["deliverables"]) / "customer"
        cli("customer-package", "--run-dir", run, log=f"{name}_package")
        verify_report(run / "reports/report.html")
        verify_report(package / "report.html")
        assert (run / "reports/methods.md").stat().st_size > 0
        cli("delivery-check", "--run-dir", run, log=f"{name}_delivery")
        cli("export-repro", "--run-dir", run, log=f"{name}_repro")
        repro = run / "reproducible_code"
        assert (repro / "config_snapshot.yaml").stat().st_size > 0
        script = repro / "rerun.sh"
        assert os.access(script, os.X_OK)
        subprocess.run(["bash", "-n", str(script)], check=True)
        with (out / f"{name}_rebuild.log").open("w") as log:
            subprocess.run([script, "report"], stdout=log, stderr=subprocess.STDOUT,
                           check=True, env={**os.environ, "ULTIMATE_ENV": str(python.parent.parent)})
        verify_report(run / "reports/report.html")
    if not args.regression:
        cli("order-readiness", "--root", out, "--output-dir", out / "order_readiness", log="readiness")


if __name__ == "__main__":
    main()
