"""Verify offline public Visium, scATAC, and Multiome with the Ultimate CLI."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
import sys
from xml.etree import ElementTree
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from ultimate.config import normalize_config
from ultimate.paths import cache_root
from xielab_order_rehearsal import verify_report

CACHE_CASES = {
    "spatial": ("mouse", {"input_h5ad": "spatial/visium_hne_adata.h5ad"}),
    "scatac": ("human", {"input_h5": "multiome/validation_feature_bc_matrix.h5",
                        "fragments": "multiome/validation_fragments.tsv.gz", "tss_reference": "multiome/tss_hg38.tsv"}),
    "multiome": ("human", {"input_h5": "multiome/filtered_feature_bc_matrix.h5", "tss_reference": "multiome/tss_hg38.tsv"}),
}


def fixture(root: Path) -> dict[str, dict[str, str]]:
    root.mkdir()
    cells = [f"cell{i}" for i in range(24)]
    genes = ["G1", "G2", "G3", "G4"]
    peaks = ["chr1:1998-2060", "chr1:3900-4100", "chr1:8000-8200", "chr2:9000-9200"]
    rng = np.random.default_rng(173)
    rna = pd.DataFrame(rng.poisson(6, (4, len(cells))), index=genes, columns=cells)
    atac = pd.DataFrame(rng.poisson(5, (4, len(cells))), index=peaks, columns=cells)
    rna.to_csv(root / "rna.tsv", sep="\t", index_label="feature_id")
    atac.to_csv(root / "peaks.tsv", sep="\t", index_label="peak_id")
    pd.DataFrame({"barcode": cells, "x": np.arange(len(cells)) % 6, "y": np.arange(len(cells)) // 6,
                  "domain": ["A"] * 12 + ["B"] * 12}).to_csv(root / "coordinates.tsv", sep="\t", index=False)
    (root / "tss.tsv").write_text("gene\tchrom\ttss\tstrand\nG1\tchr1\t2000\t+\nG2\tchr1\t8000\t-\n")
    with gzip.open(root / "fragments.tsv.gz", "wt") as handle:
        for cell in cells:
            for start, end in ((50, 220), (1990, 2040), (1999, 2179), (3951, 4071), (8000, 8296)):
                handle.write(f"chr1\t{start}\t{end}\t{cell}\t1\n")
    return {
        "spatial": {"expression_matrix": str(root / "rna.tsv"), "coordinates": str(root / "coordinates.tsv")},
        "scatac": {"peak_matrix": str(root / "peaks.tsv"), "fragments": str(root / "fragments.tsv.gz"),
                   "tss_reference": str(root / "tss.tsv")},
        "multiome": {"rna_matrix": str(root / "rna.tsv"), "atac_matrix": str(root / "peaks.tsv"),
                     "tss_reference": str(root / "tss.tsv")},
    }


def check_backend(run: Path, case: str, *, real: bool) -> tuple[str, tuple[str, ...]]:
    module = json.loads((run / "run_manifest.json").read_text())["modules"][0]
    assert module["status"].startswith("complete_"), module["skip_reasons"]
    tables = run / "results" / "tables" / case

    def table(name):
        return pd.read_table(tables / f"{name}.tsv")

    if case == "spatial":
        rows = table("spatial_autocorrelation")
        enrichment = table("spatial_neighborhood_enrichment")
        assert rows["moran_i"].notna().all()
        if real:
            assert set(rows["execution_mode"]) == {"real_squidpy_gr"}, table("spatial_neighborhood_backend_versions")
            assert set(enrichment["execution_mode"]) == {"real_squidpy_gr"} and enrichment["zscore"].notna().any()
            assert set(table("coordinate_check")["image_status"]) == {"spatial_image_available"}
        print(rows[["feature_id", "moran_i"]].head(5).to_string(index=False))
        return "spatial_autocorrelation", ("spatial_cluster", "moran_gene_spatial_map")
    if case == "scatac":
        summary = table("fragment_qc").iloc[0]
        sizes = table("fragment_size_distribution")
        assert summary.frip_status == summary.tss_enrichment_status == "computed_from_fragments", summary
        assert 0 < summary.median_cell_frip <= 1 and summary.nfr_fraction > 0 and summary.mononucleosome_fraction > 0
        assert not summary.fragments_sampled and len(table("tss_enrichment_profile")) == 4001
        if real:
            assert summary.tss_enrichment > 1 and summary.fragment_count > 1_000_000
        length_modes = sizes.loc[sizes.groupby("fragment_class")["fragment_count"].idxmax(),
                                 ["fragment_class", "fragment_length_bp", "fragment_count"]]
        print(summary[["fragment_count", "median_cell_frip", "nfr_fraction", "mononucleosome_fraction",
                       "dinucleosome_fraction", "tss_enrichment"]].to_json())
        print("Median cell TSS", table("cell_qc")["tss_enrichment"].median())
        print(length_modes.to_string(index=False))
        return "fragment_qc", ("fragment_size_distribution", "tss_enrichment_profile")
    links = table("peak_gene_links")
    summary = table("peak_gene_modality_correlation").iloc[0]
    assert set(links.linkage_scope) == {"cis_window"} and links.distance_to_tss.abs().le(250_000).all()
    assert links.pvalue.between(0, 1).all() and links.fdr.between(0, 1).all()
    if real:
        assert summary.matrix_storage == "sparse" and summary.significant_pairs_fdr_0_05 > 0
    print(summary.to_json())
    print(links[["peak_id", "gene_id", "gene_symbol", "distance_to_tss", "correlation", "pvalue", "fdr"]].head(5).to_string(index=False))
    return "peak_gene_links", ("peak_gene_correlation_heatmap", "peak_gene_distance_distribution")


def verify_customer_package(package: Path, table: str, figures: tuple[str, ...]) -> None:
    html = (package / "report.html").read_text()
    assert f"Top 10：{table}" in html
    for figure in figures:
        assert f'alt="{figure.replace("_", " ")}"' in html, figure
    prefixes = (b"/dshare/", b"/Users/", b"/tmp/", b"/private/", b"/shared/", b"/home/")
    checked = 0
    for file in package.rglob("*"):
        if file.is_file() and file.suffix in {".html", ".tsv", ".csv", ".json", ".txt", ".md", ".yaml", ".yml", ".svg"}:
            contents = file.read_bytes()
            assert not any(prefix in contents for prefix in prefixes), file
            checked += 1
    if table == "spatial_autocorrelation":
        for name in ("spatial_cluster.svg", "moran_gene_spatial_map.svg"):
            vector = package / "figures/spatial/vector" / name
            assert ElementTree.parse(vector).getroot().tag == "{http://www.w3.org/2000/svg}svg", name
    print(f"Scanned {checked} package text files; internal path matches: 0")


def run_case(out: Path, case: str, *, allow_fixture: bool = False, fixture_only: bool = False) -> None:
    checkout = Path(__file__).resolve().parents[1]
    public = cache_root() / "public_data"
    organism, inputs = CACHE_CASES[case]
    settings = {key: str(public / value) for key, value in inputs.items()}
    real = not fixture_only and all(Path(value).is_file() for value in settings.values())
    print("validation_input=public_cache" if real else "validation_input=synthetic_fixture", flush=True)
    if not real:
        if not (allow_fixture or fixture_only):
            raise FileNotFoundError(f"offline_{case}_cache_missing")
        settings = fixture(out / "fixture")[case]
    setting = {
        **settings, "enabled": True, "preset": "standard" if case == "scatac" else "publication",
        "analysis_level": "production_backend" if real else "smoke_backend", "public_dataset": real,
        "raw": {"enabled": False},
    }
    project_file = out / "project.yaml"
    run = out / "smoke_run"
    project = {"name": f"内部演练 {case}", "organism": organism}
    if not real:
        project.update(output_dir=str(run), run_mode="interactive", dataset_type="synthetic_benchmark")
    report = {"embed_images": True}
    if case == "spatial":
        report["figure_format"] = "svg"
    dataset = next(iter(settings.values()))
    project_file.write_text(yaml.safe_dump({
        "project": project,
        "samples": {"items": [{"sample_id": case, "condition": "benchmark", "input_path": dataset}]},
        "modules": {case: setting}, "report": report,
    }, allow_unicode=True))
    request = out / "analysis_request.yaml"
    request.write_text(yaml.safe_dump({"scope": "internal_rehearsal", "dataset": Path(dataset).name}))

    def cli(step, *arguments):
        with (out / f"{step}.json").open("w") as log, (out / f"{step}.err").open("w") as errors:
            subprocess.run([sys.executable, "-m", "ultimate.cli", *map(str, arguments)],
                           check=True, stdout=log, stderr=errors)
        return json.loads((out / f"{step}.json").read_text())

    if real:
        cli("intake", "prepare-intake", "--root", checkout, "--output-dir", out / "intake")
        job = cli("prepare", "prepare-job", "--root", out, "--job-id", case,
                  "--config", project_file, "--analysis-request", request)
        config = Path(job["config_path"])
        run = Path(job["directories"]["runs"]) / case
    else:
        config = project_file
    assert cli("preflight", "preflight", "--config", config)["status"].startswith("ready")
    if real:
        Path(job["approval_template"]).write_text(json.dumps({
            "approved": True, "approved_by": "internal-order-rehearsal", "approved_at": datetime.now(timezone.utc).isoformat(),
            "project_id": case, "input_path": str(config), "output_dir": str(run),
            "delivery_scope": "internal_rehearsal", "reason": "公开非患者多组学基准验收",
        }, ensure_ascii=False))
    cli("run", "run", "--config", config, "--threads", os.environ["SLURM_CPUS_PER_TASK"])
    table, figures = check_backend(run, case, real=real)
    verify_report(run / "reports/report.html")
    if not real:
        manifest = json.loads((run / "run_manifest.json").read_text())
        assert not manifest["delivery_gate"]["delivery_allowed"]
        print("Controlled synthetic fallback passed")
        return
    package = Path(job["directories"]["deliverables"]) / "customer"
    cli("package", "customer-package", "--run-dir", run)
    verify_report(package / "report.html")
    verify_customer_package(package, table, figures)
    delivery = cli("delivery", "delivery-check", "--run-dir", run)
    assert delivery["delivery_allowed"] and not delivery["summary"]["fail"], delivery["summary"]
    repro = cli("repro", "export-repro", "--run-dir", run, "--checksum-max-mb", "1024")
    hashes = pd.read_table(repro["input_checksums"]).set_index("key")
    for key, relative in inputs.items():
        fingerprint = f"modules.{case}.{key}"
        folder, filename = relative.split("/")
        expected = json.loads((public / folder / "manifest.json").read_text())["files"][filename]["sha256"]
        assert hashes.loc[fingerprint, "checksum_status"] == "hashed", fingerprint
        assert hashes.loc[fingerprint, "sha256"] == expected, fingerprint
    subprocess.run(["bash", "-n", repro["rerun_script"]], check=True)
    print("delivery checks", delivery["summary"])


def run_negative(out: Path) -> None:
    from ultimate.multiome_backend import run_multiome_backend
    from ultimate.scatac_backend import run_scatac_backend
    from ultimate.spatial_backend import run_spatial_backend

    files = fixture(out / "fixture")
    handlers = {"spatial": run_spatial_backend, "scatac": run_scatac_backend, "multiome": run_multiome_backend}

    def run(case, name, replacements, omit=()):
        settings = {key: value for key, value in files[case].items() if key not in omit}
        settings.update(replacements, enabled=True, analysis_level="smoke_backend", preset="publication")
        config = normalize_config({"modules": {case: settings}}, out)
        return handlers[case](config=config, output_dir=out / name, samples=pd.DataFrame())

    for case, key, scheme in (("spatial", "input_h5ad", "https"), ("scatac", "tss_reference", "s3"),
                               ("multiome", "input_h5mu", "ftp")):
        manifest = run(case, f"{case}_remote", {key: f"{scheme}://example.invalid/input"})
        assert manifest["backend_execution_rows"][0]["status"] == "blocked"
        assert "remote_url_not_allowed" in manifest["skip_reasons"][0]
        print(case, manifest["skip_reasons"][0])

    for name, omit, expected in (("no_fragments", ("fragments",), "handoff_fragments_required"),
                                 ("no_tss", ("tss_reference",), "missing_tss_reference")):
        replacements = {"tss_reference": str(out / "no_such_tss.tsv")} if name == "no_tss" else {}
        manifest = run("scatac", name, replacements, omit)
        frame = pd.read_table(manifest["artifacts"]["tables"]["cell_qc"])
        assert set(frame.tss_enrichment_status) == {expected} and frame.tss_enrichment.isna().all()
        assert frame.frip.isna().all() if name == "no_fragments" else frame.frip.notna().all()
        print(name, frame.frip_status.iloc[0], frame.tss_enrichment_status.iloc[0])
    manifest = run("multiome", "no_coordinates", {"tss_reference": str(out / "no_such_tss.tsv")})
    assert set(pd.read_table(manifest["artifacts"]["tables"]["peak_gene_links"]).linkage_scope) == {"trans_top_features_no_coords"}
    print("no_coordinates trans_top_features_no_coords")
    peaks = pd.read_table(files["multiome"]["atac_matrix"], index_col=0).add_prefix("unmatched_")
    mismatch = out / "mismatch.tsv"
    peaks.to_csv(mismatch, sep="\t")
    manifest = run("multiome", "no_overlap", {"atac_matrix": str(mismatch)})
    assert manifest["backend_execution_rows"][0]["status"] == "skipped"
    assert any("no_shared_barcodes" in reason for reason in manifest["skip_reasons"])
    print("no_overlap skipped")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", choices=(*CACHE_CASES, "negative"), required=True)
    parser.add_argument("--allow-fixture", action="store_true")
    parser.add_argument("--fixture-only", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if args.case == "negative":
        run_negative(out)
    else:
        run_case(out, args.case, allow_fixture=args.allow_fixture, fixture_only=args.fixture_only)


if __name__ == "__main__":
    main()
