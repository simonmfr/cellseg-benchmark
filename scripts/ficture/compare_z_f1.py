#!/usr/bin/env python
"""FICTURE F1 of 3D methods: full 2D FICTURE labels vs per-z-plane labels (each transcript from its own plane's run).

Run with main on PYTHONPATH. Usage: compare_z_f1.py <sample>. Writes results/ficture_z_vs_full_f1.csv.
"""
import pathlib
import sys

import numpy as np
import pandas as pd
import scipy.spatial as ss
import spatialdata as sd
from cellseg_benchmark import _constants as c
from cellseg_benchmark import ficture_utils as fu
from cellseg_benchmark.metrics import ficture as fm
from cellseg_benchmark.metrics.utils import read_adata

sample = sys.argv[1]
res = pathlib.Path(c.BASE_PATH) / "samples" / sample / "results"
full = fm._transcript_factors(sample, c.BASE_PATH)
points = sd.read_zarr(res.parent / "sdata_z3.zarr", selection=("points",))
z = np.rint(points[f"{sample}_transcripts"]["z"].compute().to_numpy()).astype(int)
del points


def nearest_k1(run, xy):
    f = res / run / "output/decode.pixel.sorted.tsv.gz"
    meta = fu.parse_metadata(f)
    p = fu.read_ficture_pixels(f, usecols=["X", "Y", "K1"])
    pxy = np.column_stack([p.X / float(meta["SCALE"]) + float(meta["OFFSET_X"]),
                           p.Y / float(meta["SCALE"]) + float(meta["OFFSET_Y"])])
    d, i = ss.cKDTree(pxy).query(xy, distance_upper_bound=5)
    return np.where(np.isinf(d), -1, p.K1.to_numpy()[np.minimum(i, len(p) - 1)])


per_z = full.copy()
for k in range(7):
    m = z == k
    per_z.loc[m, "factor"] = nearest_k1(f"Ficture_z{k}", full.loc[m, ["x", "y"]].to_numpy())
names = fu.factor_cell_types(fu.find_ficture_output(sample, c.BASE_PATH))
a, b = full.factor.map(names), per_z.factor.map(names)
scored = a.notna() & b.notna()
print(f"transcripts {len(full)}, both scored {scored.mean():.3f}, same label {(a == b)[scored].mean():.3f}", flush=True)

out = []
for method in sorted(p.name for p in (pathlib.Path(c.BASE_PATH) / "analysis/aging").iterdir()
                     if any(p.name.startswith(x) for x in c.methods_3D)):
    adata = read_adata("aging", method, obs_only=True)
    adata = adata[adata.obs["sample"] == sample]
    for name, factors in [("full", full), ("per_z", per_z)]:
        fm._transcript_factors = lambda s, b, f=factors: f
        r = fm.compute_ficture_f1(adata, method=method, base_path=c.BASE_PATH, n_jobs=1)
        out.append(r[r["sample"] == sample].assign(method=method, labels=name))
    print(method, "done", flush=True)

out = pd.concat(out)
out.to_csv(res / "ficture_z_vs_full_f1.csv")
f1 = out.pivot_table(index=["method", "cell_type"], columns="labels", values="f1")
f1["diff"] = f1.per_z - f1.full
pd.set_option("display.width", 200)
print(f1.xs("f1_macro_all", level=1).round(3), f1.xs("f1_micro_all", level=1).round(3),
      f1.drop(index=[x for x in f1.index.levels[1] if x.startswith("f1_")], level=1).groupby(level=1)["diff"].describe().round(3), sep="\n\n")
