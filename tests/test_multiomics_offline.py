from __future__ import annotations

import gzip
import hashlib

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy import sparse, stats

from ultimate.config import normalize_config
from ultimate.multiome_backend import _var_intervals, _var_tss
from ultimate.multiome_linkage import peak_gene_associations
from ultimate.multiomics_inputs import remote_input_key
from ultimate.reproducibility import _write_input_checksums
from ultimate.scatac_fragments import fragment_length_table, measure_fragments, tss_profile_table
from ultimate.spatial_backend import _load_spatial_data


def test_spatial_local_input_precedes_public_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("ULTIMATE_CACHE_ROOT", str(tmp_path / "cache"))
    matrix = tmp_path / "expression.tsv"
    matrix.write_text("feature_id\tA\tB\nG\t1\t2\n")
    coordinates = tmp_path / "coordinates.csv"
    coordinates.write_text("barcode,x,y,domain\nB,20,24,B\nA,10,14,A\n")
    config = normalize_config({"modules": {"spatial": {
        "public_dataset": True, "expression_matrix": matrix.name, "coordinates": coordinates.name,
    }}}, tmp_path)
    assert np.array_equal(_load_spatial_data(config)["coords"], [[10, 14], [20, 24]])
    matrix.unlink()
    with pytest.raises(FileNotFoundError):
        _load_spatial_data(config)


@pytest.mark.parametrize("scheme", ["https", "http", "ftp", "s3"])
def test_remote_spatial_input_survives_normalization_until_blocked(tmp_path, scheme):
    remote = f"{scheme}://example.invalid/never.h5ad"
    config = normalize_config({"modules": {"spatial": {"input_h5ad": remote, "public_dataset": True}}}, tmp_path)
    assert config["modules"]["spatial"]["input_h5ad"] == remote
    assert remote_input_key(config, "spatial") == "spatial.input_h5ad"
    with pytest.raises(ValueError, match="remote_url_not_allowed"):
        _load_spatial_data(config)


@pytest.mark.parametrize("headered", [False, True])
def test_native_visium_preserves_sparse_matrix_and_pixel_orientation(tmp_path, headered):
    pytest.importorskip("scanpy")
    import h5py
    from PIL import Image

    with h5py.File(tmp_path / "filtered_feature_bc_matrix.h5", "w") as handle:
        matrix = handle.create_group("matrix")
        matrix["barcodes"] = [b"B", b"A"]
        matrix["data"] = np.array([3, 9], dtype=np.int32)
        matrix["indices"] = [0, 0]
        matrix["indptr"] = [0, 1, 2]
        matrix["shape"] = [1, 2]
        features = matrix.create_group("features")
        features["id"] = [b"GENE_ID"]
        features["name"] = [b"Gene"]
        features["feature_type"] = [b"Gene Expression"]
        features["genome"] = [b"mm10"]
    spatial = tmp_path / "spatial"
    spatial.mkdir()
    positions = "A,1,1,0,14,10\nB,1,2,1,24,20\n"
    if headered:
        filename = "tissue_positions.csv"
        positions = "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n" + positions
    else:
        filename = "tissue_positions_list.csv"
    (spatial / filename).write_text(positions)
    Image.new("RGB", (30, 40)).save(spatial / "tissue_hires_image.png")
    (spatial / "scalefactors_json.json").write_text('{"tissue_hires_scalef": 0.5}')
    data = _load_spatial_data({"modules": {"spatial": {"visium_dir": str(tmp_path)}}})
    assert sparse.issparse(data["matrix"])
    assert data["spots"] == ["B", "A"]
    assert np.array_equal(data["coords"], [[20, 24], [10, 14]])
    assert data["image_status"] == "spatial_image_available"


def test_fragment_stream_unique_counts_frip_tss_and_cap(tmp_path):
    fragments = tmp_path / "fragments.tsv.gz"
    with gzip.open(fragments, "wt") as stream:
        stream.write("# 10x BED\nchr1\t5\t185\ta\t2\nchr1\t1950\t2001\ta\t3\nchr1\t5000\t5340\ta\t1\n"
                     "chr1\t1999\t2006\tb\t1\nchr1\t1999\t2006\tunknown\t2\n")
    tss = tmp_path / "tss.tsv"
    tss.write_text("gene\tchrom\ttss\tstrand\nG\tchr1\t2000\t-\n")
    metrics = measure_fragments(fragments, ["a", "b"], ["chr1:1999-2040"], tss)
    assert metrics.counts.tolist() == [3, 1]
    assert metrics.read_support == 7
    assert metrics.frip.tolist() == [1 / 3, 1]
    assert metrics.tss_status == "computed_from_fragments"
    assert metrics.tss[0] == pytest.approx(400 / 101)
    assert np.isnan(metrics.tss[1])
    sizes = fragment_length_table(metrics).groupby("fragment_class")["fragment_count"].sum()
    assert (sizes["NFR"], sizes["mononucleosome"], sizes["dinucleosome"]) == (2, 1, 1)
    assert tss_profile_table(metrics).set_index("distance_bp").loc[1995, "insertion_count"] == 1
    limited = measure_fragments(fragments, ["a", "b"], ["chr1:1999-2040"], tmp_path / "missing.tsv", 2)
    assert limited.sampled and limited.counts.sum() == 2 and limited.tss_status == "missing_tss_reference"
    assert limited.frip[0] == 0.5


def test_sparse_cis_statistics_and_missing_coordinate_scope(tmp_path):
    values = np.array([1, 3, 2, 4, 6, 5])
    rna = np.column_stack([values, 15 - values])
    atac = np.column_stack([values, [1, 4, 1, 5, 1, 4], 15 - values])
    paired = {
        "rna": sparse.csr_matrix(rna), "atac": sparse.csr_matrix(atac),
        "rna_features": ["gene", "other"], "rna_ids": ["ENSG1.1", "ENSG2.1"],
        "atac_features": ["chr1:100-120", "chr1:135-145", "chr2:100-120"],
    }
    tss = tmp_path / "tss.tsv"
    tss.write_text("gene\tchrom\ttss\tstrand\nENSG1.2\tchr1\t110\t+\n")
    links, scope, n_cells = peak_gene_associations(paired, reference=tss, window=35)
    assert (scope, n_cells) == ("cis_window", 6)
    assert set(links["peak_id"]) == {"chr1:100-120", "chr1:135-145"}
    assert links.iloc[0].gene_id == "ENSG1.1" and links.iloc[0].distance_to_tss == -1
    for row in links.itertuples():
        index = paired["atac_features"].index(row.peak_id)
        expected = stats.pearsonr(np.log1p(rna[:, 0] / rna.sum(axis=1) * 10_000),
                                  np.log1p(atac[:, index] / atac.sum(axis=1) * 10_000))
        assert (row.correlation, row.pvalue) == pytest.approx((expected.statistic, expected.pvalue))
    assert np.allclose(links["fdr"], stats.false_discovery_control(links["pvalue"]))
    fallback, scope, _ = peak_gene_associations(paired, reference=tmp_path / "missing.tsv", window=35)
    assert scope == "trans_top_features_no_coords" and fallback["distance_to_tss"].isna().all()

    var = pd.DataFrame({"chrom": ["chr1", "chr2", "chr3"], "start": [100.0, 199.0, np.nan],
                        "end": [150.0, 230.0, 310.0], "strand": ["+", "-", "-"]})
    assert _var_intervals(var) == ["chr1:100-150", "chr2:199-230", ""]
    assert _var_tss(var) == [("chr1", 100), ("chr2", 229), None]


def test_repro_hashes_native_visium_components_and_local_inputs(tmp_path):
    visium = tmp_path / "visium"
    tissue = visium / "spatial"
    tissue.mkdir(parents=True)
    names = ["input_h5", "input_h5mu", "fragments", "tss_reference"]
    payloads = {key: tmp_path / f"{key}.tsv" for key in names}
    for key, path in payloads.items():
        path.write_text(key)
    tissue_positions = tissue / "tissue_positions.csv"
    tissue_positions.write_text("positions")
    config = {"modules": {
        "spatial": {"enabled": True, "visium_dir": str(visium)},
        "scatac": {"enabled": True, **{key: str(payloads[key]) for key in ("input_h5", "fragments", "tss_reference")}},
        "multiome": {"enabled": True, "input_h5mu": str(payloads["input_h5mu"]), "tss_reference": "s3://invalid/prior"},
    }}
    snapshot = tmp_path / "config_snapshot.yaml"
    snapshot.write_text(yaml.safe_dump(config))
    output = tmp_path / "checksums.tsv"
    _write_input_checksums({"config_snapshot": str(snapshot)}, output, checksum_max_bytes=1024)
    rows = pd.read_table(output).set_index("key")
    assert rows.loc["modules.spatial.visium_dir.spatial/tissue_positions.csv", "sha256"] == hashlib.sha256(b"positions").hexdigest()
    for key in names:
        module = "multiome" if key == "input_h5mu" else "scatac"
        assert rows.loc[f"modules.{module}.{key}", "sha256"] == hashlib.sha256(key.encode()).hexdigest()
    assert "s3://" not in output.read_text()
