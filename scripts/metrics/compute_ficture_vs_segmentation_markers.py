#!/usr/bin/env python
"""Marker F1 of FICTURE and segmentation labels on the same transcripts.

Transcripts inside a segmented cell get two labels: FICTURE (top factor) and the cell type of their cell.
Positive-marker transcripts (ABC Atlas, unique to one cell type) are scored against both, per cell type.
Writes metrics/merged/ficture/marker_f1_ficture_vs_segmentation.csv (sample, method, labels, cell_type, f1).
Usage: compute_ficture_vs_segmentation_markers.py <sample> [<sample> ...]   (aging samples)
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
from cellseg_benchmark import _constants as c
from cellseg_benchmark.metrics import get_positive_markers
from cellseg_benchmark.metrics import ficture as fm
from cellseg_benchmark.metrics.utils import read_adata

raw = {v: k for k, v in c.method_names.items()}
methods = [raw[m] for m in c.main_methods if not raw[m].startswith(("Ficture", "Negative_Control"))]
out = []
for method in methods:
    obs = read_adata("aging", method, obs_only=True).obs
    obs = obs.set_axis(fm.boundary_ids(obs.index, method))
    for s in sys.argv[1:]:
        _, d = fm._labelled_transcripts(s, obs.loc[obs["sample"] == s, "cell_type_revised"], method, c.BASE_PATH, gene=True)
        owner = pd.DataFrame([(g, c.true_cluster.get(k, k)) for k, genes in get_positive_markers(subset_genes=set(d.gene)).items() for g in genes],
                             columns=["gene", "owner"]).drop_duplicates()
        d = d.merge(owner[~owner.gene.duplicated(keep=False)], on="gene")
        for labels in ["ficture", "segmentation"]:
            conf = pd.crosstab(d.owner, d[labels])
            types = conf.index.intersection(conf.columns)
            f1 = 2 * np.diag(conf.loc[types, types]) / (conf.loc[types].sum(axis=1) + conf[types].sum())
            out.append(pd.DataFrame({"cell_type": types, "f1": f1.to_numpy()}).assign(sample=s, method=method, labels=labels))
    print(method, "done", flush=True)
path = pathlib.Path(c.BASE_PATH) / "metrics/merged/ficture/marker_f1_ficture_vs_segmentation.csv"
path.parent.mkdir(parents=True, exist_ok=True)
pd.concat(out).to_csv(path, index=False)
