#!/usr/bin/env python
"""Per-z-plane FICTURE runs vs the full run: same top factor per transcript, by full-run cell type.

Control: Ficture_zsub, every 7th transcript regardless of z (same density as one plane).
Agreement is reported per factor cell type and per FICTURE F1 category (true_cluster, unscored dropped).
Marker F1: positive-marker transcripts of each cell type vs the cell type of their factor (accuracy, not agreement).
Usage: compare_z_planes.py <sample>. Writes results/ficture_z_vs_full_{agreement,agreement_scored,composition,marker_f1}.csv.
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
from cellseg_benchmark.metrics import get_positive_markers

sample = sys.argv[1]
base = pathlib.Path(__file__).resolve().parents[2] / "data"
res = base / "samples" / sample / "results"
path = yaml.safe_load(open(base / "misc/sample_metadata.yaml"))[sample]["path"]
t = pd.read_csv(f"{path}/detected_transcripts.csv", usecols=["global_x", "global_y", "global_z", "gene"])
t = t[t.gene != "Mbp"].reset_index(drop=True)
t["plane"] = np.where(t.index % 7 == 0, "sub", "")  # same rows as the awk filter in ficture.sh
t = t[~t.gene.str.contains("Blank", case=False)].astype({"gene": "category"})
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
sub = (t.plane == "sub").to_numpy()
t = pd.concat([t.assign(plane=t.global_z.astype(str), z=-1), t[sub].assign(z=top_factor("Ficture_zsub", xy[sub]))], ignore_index=True)
for z in range(7):
    m = (t.plane == str(z)).to_numpy()
    t.loc[m, "z"] = top_factor(f"Ficture_z{z}", t.loc[m, ["global_x", "global_y"]].to_numpy())
    print(f"z{z} done", flush=True)

legacy = c.ficture_factor_to_celltype
ren = {"Neurons-Dopa-Gaba": "Neurons-Dopa", "Neurons-Immature": "Neurons-Granule-Immature"}
names = {int(k): ren.get(v, v) for k, v in legacy.items()} | {-1: "unmapped"}
scored = {int(k): c.true_cluster.get(v) for k, v in legacy.items()}
t["cell_type"], t["z_type"], t["same"] = t.full.map(names), t.z.map(names), t.full == t.z
t["scored"], t["z_scored"] = t.full.map(scored), t.z.map(scored)
t["same_scored"] = t.scored == t.z_scored


def table(d, row, same):
    a = d.pivot_table(index=row, columns="plane", values=same, aggfunc="mean")
    a.loc["all"] = d.groupby("plane")[same].mean()
    planes = d[d.plane != "sub"]
    a["all_planes"] = planes.groupby(row)[same].mean()
    a.loc["all", "all_planes"] = planes[same].mean()
    a["n"] = planes[row].value_counts()
    a.loc["all", "n"] = len(planes)
    return a[[*map(str, range(7)), "all_planes", "sub", "n"]].sort_values("n", ascending=False)


agreement = table(t, "cell_type", "same")
agreement_scored = table(t[t.scored.notna()], "scored", "same_scored")
pos = get_positive_markers(subset_genes=set(t.gene.cat.categories))
owner = pd.DataFrame([(g, c.true_cluster.get(k, k)) for k, gs in pos.items() for g in gs], columns=["gene", "type"]).drop_duplicates()
owner = owner[~owner.gene.duplicated(keep=False)].set_index("gene").type
mk = t[t.gene.isin(owner.index)].assign(owner=lambda d: d.gene.astype(str).map(owner))


def marker_f1(d, col):
    conf = pd.crosstab(d.owner, d[col].fillna("unscored"))
    types = conf.index.intersection(conf.columns)
    f1 = 2 * pd.Series(np.diag(conf.loc[types, types]), index=types) / (conf.loc[types].sum(axis=1) + conf[types].sum())
    return pd.concat([f1, pd.Series({"macro": f1.mean()})])


marker = pd.concat({"full": marker_f1(mk[mk.plane != "sub"], "scored"),
                    **{p: marker_f1(g, "z_scored") for p, g in mk.groupby("plane")}}, axis=1)
composition = pd.concat({"full": t[t.plane != "sub"].cell_type.value_counts(normalize=True),
                         **{p: g.z_type.value_counts(normalize=True) for p, g in t.groupby("plane")}}, axis=1)
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 20)
print(agreement.round(3), agreement_scored.round(3), composition.round(4), marker.round(3), sep="\n\n")
agreement.to_csv(res / "ficture_z_vs_full_agreement.csv")
agreement_scored.to_csv(res / "ficture_z_vs_full_agreement_scored.csv")
composition.to_csv(res / "ficture_z_vs_full_composition.csv")
marker.to_csv(res / "ficture_z_vs_full_marker_f1.csv")
