#!/usr/bin/env python
"""Per-z-plane FICTURE runs vs the full run: same top factor per transcript, by full-run cell type.

Usage: compare_z_planes.py <sample>. Writes results/ficture_z_vs_full_{agreement,composition}.csv.
"""
import pathlib
import sys

import numpy as np
import pandas as pd
import yaml
from scipy.spatial import cKDTree

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from cellseg_benchmark import _constants as c
from cellseg_benchmark import ficture_utils as fu

sample = sys.argv[1]
base = pathlib.Path(__file__).resolve().parents[2] / "data"
res = base / "samples" / sample / "results"
path = yaml.safe_load(open(base / "misc/sample_metadata.yaml"))[sample]["path"]
t = pd.read_csv(f"{path}/detected_transcripts.csv", usecols=["global_x", "global_y", "global_z", "gene"])
t = t[(t.gene != "Mbp") & ~t.gene.str.contains("Blank", case=False)].drop(columns="gene")
t["global_z"] = t.global_z.astype(int)
xy = t[["global_x", "global_y"]].to_numpy()


def top_factor(run, xy):
    f = res / run / "output/decode.pixel.sorted.tsv.gz"
    meta = fu.parse_metadata(f)
    p = fu.read_ficture_pixels(f, usecols=["X", "Y", "K1"])
    pxy = np.column_stack([p.X / float(meta["SCALE"]) + float(meta["OFFSET_X"]),
                           p.Y / float(meta["SCALE"]) + float(meta["OFFSET_Y"])])
    d, i = cKDTree(pxy).query(xy, distance_upper_bound=5)
    return np.where(np.isinf(d), -1, p.K1.to_numpy()[np.minimum(i, len(p) - 1)])


t["full"] = top_factor("Ficture", xy)
t["z"] = -1
for z in sorted(t.global_z.unique()):
    m = (t.global_z == z).to_numpy()
    t.loc[m, "z"] = top_factor(f"Ficture_z{z}", xy[m])
    print(f"z{z} done", flush=True)

ren = {"Neurons-Dopa-Gaba": "Neurons-Dopa", "Neurons-Immature": "Neurons-Granule-Immature"}
names = {int(k): ren.get(v, v) for k, v in c.ficture_factor_to_celltype.items()} | {-1: "unmapped"}
t["cell_type"], t["z_type"], t["same"] = t.full.map(names), t.z.map(names), t.full == t.z

agreement = t.pivot_table(index="cell_type", columns="global_z", values="same", aggfunc="mean")
agreement["all_planes"] = t.groupby("cell_type").same.mean()
agreement["mapped_only"] = t[t.z >= 0].groupby("cell_type").same.mean()
agreement["n"] = t.cell_type.value_counts()
agreement.loc["all"] = [*t.groupby("global_z").same.mean(), t.same.mean(), t[t.z >= 0].same.mean(), len(t)]
composition = pd.concat({"full": t.cell_type.value_counts(normalize=True),
                         **{f"z{z}": g.z_type.value_counts(normalize=True) for z, g in t.groupby("global_z")}}, axis=1)
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(agreement.sort_values("n", ascending=False).round(3), composition.round(4), sep="\n\n")
agreement.to_csv(res / "ficture_z_vs_full_agreement.csv")
composition.to_csv(res / "ficture_z_vs_full_composition.csv")
