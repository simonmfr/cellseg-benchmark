#!/usr/bin/env python
"""Vessel continuity: connected vascular areas in FICTURE vs segmentation.

Vascular = ECs, Pericytes, SMCs. On a 2 µm grid, FICTURE marks cells whose nearest FICTURE pixel (within 2 µm) is vascular;
each method marks the raster of its vascular cells' outlines (3D: all z-planes).
Vessels: vascular area connected after bridging gaps up to ~4 µm (one 2 µm dilation), same for all.
Writes metrics/merged/ficture/vessel_components.csv (sample, method, vascular area in µm² per vessel).
Usage: compute_vessel_continuity.py <sample> [<sample> ...]   (aging samples)
"""
import pathlib
import sys

import numpy as np
import pandas as pd
import spatialdata as sd
from rasterio.features import rasterize
from rasterio.transform import Affine
from scipy import ndimage
from scipy.spatial import cKDTree
from spatialdata._io.io_shapes import _read_shapes

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
from cellseg_benchmark import _constants as c
from cellseg_benchmark import crop_plots as cp
from cellseg_benchmark.metrics import ficture as fm
from cellseg_benchmark.metrics.utils import read_adata

res, vascular = 2.0, ["ECs", "Pericytes", "SMCs"]
base = pathlib.Path(c.BASE_PATH)
raw = {v: k for k, v in c.method_names.items()}
methods = [raw[m] for m in c.main_methods if not raw[m].startswith(("Ficture", "Negative_Control"))]
obs = {m: read_adata("aging", m, obs_only=True).obs for m in methods}
out = []
for s in sys.argv[1:]:
    p = cp._ficture_pixels(s)
    x0, y0 = p.x.min(), p.y.min()
    shape = (int(np.ptp(p.y) / res) + 1, int(np.ptp(p.x) / res) + 1)
    gy, gx = np.indices(shape)
    d, i = cKDTree(p[["x", "y"]].to_numpy()).query(np.column_stack([x0 + (gx.ravel() + 0.5) * res, y0 + (gy.ravel() + 0.5) * res]), distance_upper_bound=res)
    del gx, gy
    mask = np.zeros(d.size, bool)
    mask[np.isfinite(d)] = p.cell_type.isin(vascular).to_numpy()[i[np.isfinite(d)]]
    masks = {"FICTURE": mask.reshape(shape)}
    del d, i, mask
    for m in methods:
        o = obs[m][obs[m]["sample"] == s]
        ids = set(fm.boundary_ids(o.index[o.cell_type_revised.isin(vascular)], m))
        b = sd.transform(_read_shapes(base / "samples" / s / "sdata_z3.zarr" / "shapes" / f"boundaries_{m}"), to_coordinate_system="micron")
        g = b.geometry[np.asarray(pd.Index(b["cell_id"] if "cell_id" in b.columns else b.index).astype(str).isin(ids))]
        masks[m] = rasterize(g, out_shape=shape, transform=Affine(res, 0, x0, 0, res, y0)).astype(bool) if len(g) else np.zeros(shape, bool)
    for m, mk in masks.items():
        lab, _ = ndimage.label(ndimage.binary_dilation(mk), structure=np.ones((3, 3)))  # gaps up to ~4 µm bridged
        area = np.bincount(lab[mk])[1:] * res**2
        out.append(pd.DataFrame({"area": area[area > 0]}).assign(sample=s, method=m))
    print(s, "done", flush=True)
path = base / "metrics/merged/ficture/vessel_components.csv"
path.parent.mkdir(parents=True, exist_ok=True)
pd.concat(out).to_csv(path, index=False)
