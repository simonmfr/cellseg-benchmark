"""Checks on the processed data; run on the cluster with `pytest -m data`."""

import pathlib

import pytest
import spatialdata as sd
import yaml

from cellseg_benchmark import BASE_PATH, _constants
from cellseg_benchmark.metrics import read_adata

base = pathlib.Path(BASE_PATH)
if not (base / "samples").is_dir():
    pytest.skip("processed data not available", allow_module_level=True)

pytestmark = pytest.mark.data


@pytest.mark.parametrize("cohort", sorted(p.name for p in (base / "analysis").iterdir() if p.is_dir()))
def test_integrated_adatas(cohort):
    bad = []
    for method in sorted(p.name for p in (base / "analysis" / cohort).iterdir()):
        adata = read_adata(cohort, method, obs_only=True)
        if adata is None:
            continue
        if method not in _constants.method_names:
            bad.append(f"{method}: no figure label")
        if adata.obs.cell_type_revised.isna().any():
            bad.append(f"{method}: cells without cell_type_revised")
        if not {"sample", "slide"} <= set(adata.obs):
            bad.append(f"{method}: sample or slide missing")
    assert not bad, bad


def test_master_sdata():
    meta = yaml.safe_load(open(base / "misc" / "sample_metadata.yaml"))
    sample = next(s for s in meta if (base / "samples" / s / "sdata_z3.zarr").exists())
    sdata = sd.read_zarr(base / "samples" / sample / "sdata_z3.zarr", selection=("shapes", "tables"))
    bad = []
    for name, table in sdata.tables.items():
        method = name.removeprefix("adata_")
        if f"boundaries_{method}" not in sdata.shapes:
            bad.append(f"{method}: no boundaries")
            continue
        shapes = sdata[f"boundaries_{method}"]
        if not {"micron", "pixel"} <= set(sd.transformations.get_transformation(shapes, get_all=True)):
            bad.append(f"{method}: micron or pixel transformation missing")
        ids = shapes["cell_id"] if "cell_id" in shapes else shapes.index.to_series()
        if "cell_id" not in table.obs or not set(table.obs.cell_id.astype(str)) <= set(ids.astype(str)):
            bad.append(f"{method}: cell ids of the table missing in the boundaries")
    assert not bad, f"{sample}: {bad}"
