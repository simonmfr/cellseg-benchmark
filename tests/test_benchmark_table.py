import pandas as pd
import pytest

from cellseg_benchmark.metrics import benchmark_table as bt

# best, middle, worst method, a control beating all of them, and an excluded method
raw = pd.DataFrame(
    {
        "method": [
            "vpt_2D_DAPI_PolyT",
            "Cellpose_1_DAPI_PolyT",
            "Cellpose_1_nuclei_model",
            "Negative_Control_Voronoi",
            "Negative_Control_Visium",
        ],
        "silhouette_score": [0.3, 0.2, 0.1, 0.9, 0.9],
        "MECR": [0.02, 0.05, 0.10, 0.01, 0.01],
        "f1_score": [0.8, 0.6, 0.4, 0.9, 0.9],
        "f1": [0.7, 0.5, 0.3, 0.9, 0.9],
        "low_z_integrity_pct": [12.0, 15.0, 20.0, 11.0, 11.0],
        "n_cells": [100, 200, 400, 300, 300],
    }
).assign(
    sample="s1",
    cell_type="ECs",
    cell_type_revised="all",
    gene1="all",
    signal_threshold=2,
    z_integrity_threshold=0.7,
    volume_final=1000.0,
    elongation=0.3,
    intensities_DAPI=1.0,
    assigned_count_qced=10_000,
    total_count=20_000,
    tissue_mm2=1.0,
)


def tables(data=raw):
    """All metric tables from one frame; Ficture F1 adds rows that must be ignored."""
    return {name: data for name in bt.metric_tables} | {
        "ficture_f1": pd.concat(
            [data, data.assign(cell_type="BAMs", f1=0.0), data.assign(cell_type="f1_macro_all", f1=0.0)]
        ),
        "z_integrity_tissue": pd.DataFrame({"sample": [data["sample"].iloc[0]], "low_z_integrity_pct": [10.0]}),
    }


def test_benchmark_table():
    df, _ = bt.build_benchmark_table(tables())
    best, worst = "Cellpose1 P VPT", "Cellpose1 N Sopa"

    assert df[~df.is_control].index.tolist() == [best, "Cellpose1 P Sopa", worst]
    assert "Visium" not in df.index
    assert df[bt.metrics].stack().between(0, 1).all()

    ranked = ["silhouette_score", "marker_f1", "ficture_f1_score", "low_z_integrity_vs_tissue"]
    assert (df.loc[best, ranked] == 1).all()
    assert (df.loc[worst, ranked] == 0).all()
    assert df.loc["Cellpose1 P Sopa", "marker_f1"] == pytest.approx(0.5)
    assert df.loc["Voronoi", "silhouette_score"] == 1

    assert df.loc[best, "low_z_integrity_vs_tissue_raw"] == 2
    assert df.loc[best, "ficture_f1_score_raw"] == 0.7
    assert df.loc[best, "cells_per_mm2_raw"] == 100
    assert df.total_score.is_monotonic_decreasing


def test_combined_table(tmp_path):
    for cohort, data in [("c1", raw), ("c2", raw.iloc[[0, 2, 3]].assign(sample="s2"))]:
        for table, frame in tables(data).items():
            path = tmp_path / "metrics" / cohort / bt.metric_tables[table] / f"{table}.csv"
            path.parent.mkdir(parents=True, exist_ok=True)
            frame.to_csv(path)

    tables_by, _ = bt.build_benchmark_tables(["c1", "c2"], base_path=tmp_path)
    combined = tables_by["combined"]
    assert combined.partial[combined.partial].index.tolist() == ["Cellpose1 P Sopa"]
    assert set(combined.index) == set(tables_by["c1"].index)
