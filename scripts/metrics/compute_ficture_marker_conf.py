#!/usr/bin/env python
"""FICTURE vs marker genes: positive-marker transcripts of each cell type per FICTURE cell type, per benchmark sample.

Markers: ABC Atlas positive markers unique to one cell type (as in marker F1).
Writes metrics/merged/ficture/ficture_marker_conf.csv (owner, ficture, n, sample).
"""
import pathlib
import sys

import pandas as pd
import spatialdata as sd

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
from cellseg_benchmark import _constants as c
from cellseg_benchmark import ficture_utils as fu
from cellseg_benchmark.metrics import get_positive_markers
from cellseg_benchmark.metrics import ficture as fm

base = pathlib.Path(c.BASE_PATH)
samples = sorted(set().union(*(pd.read_csv(base / "metrics" / cohort / "ficture/ficture_f1.csv")["sample"]
                               for cohort in ["aging", "ABCAtlas", "VizgenMouseBrain"])) - {"all_samples"})
out = []
for s in samples:
    t = fm._transcript_factors(s, c.BASE_PATH)
    t["gene"] = sd.read_zarr(base / "samples" / s / "sdata_z3.zarr", selection=("points",))[f"{s}_transcripts"]["gene"].compute().astype(str).to_numpy()
    t["ficture"] = t.factor.map(fu.factor_cell_types(fu.find_ficture_output(s, c.BASE_PATH)))
    owner = pd.DataFrame([(g, c.true_cluster.get(k, k)) for k, genes in get_positive_markers(subset_genes=set(t.gene)).items() for g in genes],
                         columns=["gene", "owner"]).drop_duplicates()
    owner = owner[~owner.gene.duplicated(keep=False)]
    out.append(t.merge(owner, on="gene").groupby(["owner", "ficture"]).size().rename("n").reset_index().assign(sample=s))
    print(s, "done", flush=True)
path = base / "metrics/merged/ficture/ficture_marker_conf.csv"
path.parent.mkdir(parents=True, exist_ok=True)
pd.concat(out).to_csv(path, index=False)
