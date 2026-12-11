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

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
from cellseg_benchmark import _constants as c
from cellseg_benchmark import crop_plots as cp

base = pathlib.Path(c.BASE_PATH)
raw = {v: k for k, v in c.method_names.items()}
methods = [raw[m] for m in c.main_methods if not raw[m].startswith(("Ficture", "Negative_Control"))]
out = []
for s in sys.argv[1:]:
    masks, _ = cp.vessel_masks(s, methods)
    for m, mk in masks.items():
        area = np.bincount(cp.vessels(mk).ravel())[1:] * 2.0**2
        out.append(pd.DataFrame({"area": area[area > 0]}).assign(sample=s, method=m))
    print(s, "done", flush=True)
path = base / "metrics/merged/ficture/vessel_components.csv"
path.parent.mkdir(parents=True, exist_ok=True)
pd.concat(out).to_csv(path, index=False)
