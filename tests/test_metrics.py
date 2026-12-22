import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from conftest import markers
from shapely.geometry import box

from cellseg_benchmark.metrics import (
    compute_f1,
    compute_marker_F1_score,
    compute_MECR_score,
    compute_metric,
    compute_metric_for_all_methods,
    compute_negative_marker_purity,
    compute_z_integrity,
    ovrl,
)


def test_f1_counts():
    f1 = compute_f1(["a", "a", "b", "b"], ["a", "b", "b", None])
    assert f1.loc["a", ["tp", "fp", "fn"]].tolist() == [1, 0, 1]
    assert f1.loc["b", ["tp", "fp", "fn"]].tolist() == [1, 1, 0]
    assert f1.loc["a", "f1"] == pytest.approx(2 / 3)
    assert (compute_f1(list("aabc"), list("aabc")).f1 == 1).all()


def test_mecr(adata, marker_csv):
    mecr = compute_MECR_score(adata, data_path=marker_csv.parent)
    assert (mecr.MECR == 0).all()
    assert mecr.query("gene1 == 'all'")["sample"].tolist() == ["s1", "s2"]

    adata.layers["volume_log1p_norm"][:] = 1
    assert (compute_MECR_score(adata, data_path=marker_csv.parent).MECR == 1).all()


def test_marker_f1(adata, marker_csv):
    f1 = compute_marker_F1_score(adata, "cell_type_revised", data_path=marker_csv.parent)
    assert len(f1) == 2 * 9
    assert (f1.f1_score == 1).all()

    shuffled = compute_marker_F1_score(adata[:, ::-1].copy(), "cell_type_revised", data_path=marker_csv.parent)
    pd.testing.assert_frame_equal(f1, shuffled)


def test_negative_marker_purity(adata):
    types = list(markers)
    genes = sum(markers.values(), [])
    negative = pd.DataFrame([[g not in markers[t] for g in genes] for t in types], index=types, columns=genes)
    ratio_sc = negative * 0.0

    clean = compute_negative_marker_purity(adata, negative, ratio_sc)
    assert (clean.negative_marker_purity == 1).all()

    adata.layers["counts"][adata.obs.cell_type_revised == "Microglia", 0] = 1
    leaky = compute_negative_marker_purity(adata[:, ::-1].copy(), negative, ratio_sc)
    assert leaky.negative_marker_purity.tolist() == pytest.approx([17 / 18] * 3)


def test_z_integrity(monkeypatch):
    integrity = np.full((10, 10), 0.9)
    integrity[:, :5] = 0.5
    monkeypatch.setattr(ovrl, "load_z_integrity_maps", lambda *a: (integrity, np.full((10, 10), 5.0), (0, 0)))
    monkeypatch.setattr(ovrl, "_cells", lambda *a: gpd.GeoSeries([box(3, 0, 7, 10)], index=["c0"]))
    adata = ad.AnnData(obs=pd.DataFrame({"sample": ["s1"]}, index=["c0"]))

    z = compute_z_integrity(
        adata, "vpt_2D_DAPI_PolyT", base_path=None, signal_thresholds=(2,), z_integrity_thresholds=(0.7,)
    )
    assert z["sample"].tolist() == ["s1", "all_samples"]
    assert z.low_z_integrity_pct.tolist() == [50, 50]
    assert z.coverage_pct.tolist() == [40, 40]
    assert compute_z_integrity(adata, "vpt_3D_DAPI_PolyT", base_path=None) is None


def test_compute_metric_upserts(tmp_path, adata):
    for method in ["m1", "m2"]:
        path = tmp_path / "analysis" / "c" / method / "adatas"
        path.mkdir(parents=True)
        adata.write_h5ad(path / "adata_integrated.h5ad.gz", compression="gzip")

    def metric(adata, value, **kwargs):
        return pd.DataFrame({"value": [value]})

    def run(method, value, overwrite=False):
        compute_metric(metric, "c", method, "r.csv", base_path=tmp_path, value=value, overwrite=overwrite)
        return pd.read_csv(tmp_path / "metrics" / "c" / "r.csv", index_col=0).set_index("method").value.to_dict()

    assert compute_metric_for_all_methods(metric, "c", "r.csv", base_path=tmp_path, value=1).value.tolist() == [1, 1]
    assert run("m1", 2) == {"m1": 1, "m2": 1}
    assert run("m1", 2, overwrite=True) == {"m2": 1, "m1": 2}

    (tmp_path / "analysis" / "c" / "m1" / "adatas" / "adata_integrated.h5ad.gz").unlink()
    assert run("m1", 3) == {"m2": 1}
