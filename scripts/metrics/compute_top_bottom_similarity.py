#!/usr/bin/env python
"""Compute the top-bottom similarity (SegTraQ) of a cohort's main 2D and 3D methods, one CSV per method.

Writes metrics/<cohort>/top_bottom_similarity/methods/<method>.csv, so methods can run as parallel jobs.
"""

import argparse
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))

from cellseg_benchmark import BASE_PATH, _constants
from cellseg_benchmark.metrics import compute_top_bottom_similarity
from cellseg_benchmark.metrics.utils import compute_metric

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort", help="Cohort name.")
    parser.add_argument("--methods", nargs="+", help="Methods to score (default: main methods in the cohort).")
    parser.add_argument("--n_jobs", type=int, default=8, help="Samples scored in parallel.")
    parser.add_argument("--overwrite", action="store_true", help="Recompute methods already present.")
    args = parser.parse_args()

    present = {p.name for p in (pathlib.Path(BASE_PATH) / "analysis" / args.cohort).iterdir()}
    methods = args.methods or [m for m, name in _constants.method_names.items() if name in _constants.main_methods and m in present]
    for method in methods:
        compute_metric(
            compute_top_bottom_similarity,
            cohort=args.cohort,
            method=method,
            results_name=f"top_bottom_similarity/methods/{method}.csv",
            overwrite=args.overwrite,
            obs_only=True,
            n_jobs=args.n_jobs,
        )
