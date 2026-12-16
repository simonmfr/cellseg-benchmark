"""Top-bottom similarity (SegTraQ): how similar the expression in the top and bottom of a cell is."""

import itertools
import pathlib

import joblib
import numpy as np
import pandas as pd
import scipy.sparse
import scipy.stats
import spatialdata as sd
from spatialdata._io.io_shapes import _read_shapes

from .. import _constants
from .. import sdata_utils as su
from .ovrl import load_z_integrity_maps
from .utils import boundary_cell_ids


def top_bottom_similarity(bottom, top, n_permutations=200, min_transcripts=10, min_genes=5, scale=1e4, rng=None):
    """Top-bottom similarity of one cell from its bottom and top gene counts.

    Pearson correlation of log1p(scale * x / total) profiles minus its mean under
    permutations that redistribute the pooled transcripts between bottom and top.
    About 0 means uniform in z, negative means mixed in z. Returns (score, lower-tail
    permutation p-value), NaN if the cell has too few transcripts or genes.

    Reimplements segtraq.vl.similarity_top_bottom (github.com/LazDaria/SegTraQ @ bb1faf0;
    Lazic, Meyer-Bender et al. 2026, doi:10.64898/2026.12.08.772380), whose spatialdata>=0.8
    does not fit the benchmark envs; identical results for the same seeds.
    """
    pooled = bottom + top
    expressed = pooled > 0
    if bottom.sum() < min_transcripts or top.sum() < min_transcripts or expressed.sum() < min_genes:
        return np.nan, np.nan
    b = np.zeros((n_permutations + 1, pooled.size))
    b[0] = bottom
    b[1:, expressed] = (rng or np.random.default_rng()).multivariate_hypergeometric(pooled[expressed], bottom.sum(), size=n_permutations, method="count")
    a, b = (np.log1p(scale * m / m.sum(1, keepdims=True)) for m in (b, pooled - b))
    a, b = a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)
    with np.errstate(invalid="ignore"):
        r = (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))
    null = r[1:][np.isfinite(r[1:])]
    return r[0] - null.mean(), (1 + (null <= r[0] + 1e-12).sum()) / (null.size + 1)


def top_bottom_similarity_per_cell(adata, method, base_path, sample_col="sample", q=0.3, correct_z_drift=True, signal_threshold=2, n_jobs=8, **kwargs):
    """Top-bottom similarity, transcript count, z planes and mean z integrity of each cell.

    Transcripts are assigned to the cells of ``adata`` by their outlines (3D methods:
    the outline of the transcript's own z plane), then scored as segtraq.vl.similarity_top_bottom
    with its defaults: bottom and top are the transcripts at or below the ``q`` and at or
    above the ``1 - q`` quantile of the cell's z, after removing a plane z ~ x + y fitted
    to the assigned transcripts (``correct_z_drift``). Mean z integrity is the ovrlpy VSI
    at the cell's transcripts on pixels with signal above ``signal_threshold``, for
    stratification only.

    Args:
        adata: Integrated AnnData for one method; needs ``sample_col`` in ``.obs``.
        method: Segmentation method name.
        base_path: Benchmark base directory.
        sample_col: ``.obs`` column holding the sample names.
        q: Quantile of z defining bottom and top.
        correct_z_drift: Remove the tissue tilt before splitting.
        signal_threshold: Minimum ovrlpy signal of a pixel to count for z integrity.
        n_jobs: Samples scored in parallel.
        **kwargs: Passed to ``top_bottom_similarity``.

    Returns:
        DataFrame indexed like ``adata.obs`` with columns top_bottom_similarity,
        top_bottom_p, n_transcripts, z_planes, z_integrity (NaN for cells without transcripts).
    """
    per_sample = joblib.Parallel(n_jobs=n_jobs)(
        joblib.delayed(_top_bottom_sample)(sample, obs, method, base_path, q, correct_z_drift, signal_threshold, **kwargs)
        for sample, obs in adata.obs.groupby(sample_col, observed=True)
    )
    return pd.concat(per_sample).reindex(adata.obs.index.astype(str))


def _top_bottom_sample(sample, obs, method, base_path, q, correct_z_drift, signal_threshold, **kwargs):
    """``top_bottom_similarity_per_cell`` for the cells ``obs`` of one sample."""
    zarr = pathlib.Path(base_path) / "samples" / sample / "sdata_z3.zarr"
    tx = pd.read_parquet(zarr / "points" / f"{sample}_transcripts" / "points.parquet", columns=["x", "y", "z", "gene"])
    tx = tx[~tx["gene"].astype(str).str.startswith("Blank")]
    genes = pd.Index(tx["gene"].unique())
    integrity, signal, shift = load_z_integrity_maps(sample, base_path)
    r = np.clip(np.floor(tx["y"].to_numpy() + shift[1]).astype(int), 0, integrity.shape[0] - 1)
    c = np.clip(np.floor(tx["x"].to_numpy() + shift[0]).astype(int), 0, integrity.shape[1] - 1)
    tx["z_integrity"] = np.where(signal[r, c] > signal_threshold, integrity[r, c], np.nan)

    cells = sd.transform(_read_shapes(zarr / "shapes" / f"boundaries_{method}"), to_coordinate_system="micron")
    if "radius" in cells:
        cells.geometry = cells.geometry.buffer(cells["radius"])
    cells["cell"] = pd.Index(cells["cell_id"] if "cell_id" in cells else cells.index).astype(str)
    if method.startswith(tuple(_constants.methods_3D)):
        plane = cells[next(c for c in ("ZIndex", "layer", "z_plane") if c in cells)].astype(float)
        tx = pd.concat([su.assign_points_to_polygons(t, cells[plane == z], polygon_id_col="cell", output_col="cell") for z, t in tx.groupby("z")])
    else:
        tx = su.assign_points_to_polygons(tx, cells, polygon_id_col="cell", output_col="cell")
    ids = obs.index.astype(str)
    tx["cell"] = tx["cell"].map(dict(zip(boundary_cell_ids(obs.index, method), ids)))
    tx = tx.dropna(subset=["cell"]).reset_index(drop=True)

    tx["z_split"] = tx["z"].astype(float)
    if correct_z_drift:
        fit = np.random.default_rng(0).choice(len(tx), size=min(len(tx), 1_000_000), replace=False)
        coef = np.linalg.lstsq(np.c_[tx["x"].to_numpy()[fit], tx["y"].to_numpy()[fit], np.ones(fit.size)], tx["z_split"].to_numpy()[fit], rcond=None)[0]
        tx["z_split"] -= coef[2] + coef[0] * tx["x"] + coef[1] * tx["y"]
    g = tx.groupby("cell")["z_split"]
    lo, hi = tx["cell"].map(g.quantile(q)), tx["cell"].map(g.quantile(1 - q))
    part = np.select([(lo < hi) & (tx["z_split"] <= lo), (lo < hi) & (tx["z_split"] >= hi)], [0, 1], -1)
    keep = part >= 0
    rows = 2 * ids.get_indexer(tx["cell"])[keep] + part[keep]
    counts = scipy.sparse.csr_matrix((np.ones(keep.sum()), (rows, genes.get_indexer(tx["gene"][keep]))), shape=(2 * len(ids), len(genes)))
    seeds = np.random.default_rng(42).integers(0, np.iinfo(np.uint32).max, size=len(ids), dtype=np.uint32)
    scores = [top_bottom_similarity(*counts[2 * i : 2 * i + 2].toarray().astype(int), rng=np.random.default_rng(int(seed)), **kwargs) for i, seed in enumerate(seeds)]
    return pd.DataFrame(scores, index=ids, columns=["top_bottom_similarity", "top_bottom_p"]).assign(
        n_transcripts=tx.groupby("cell").size(), z_planes=tx.groupby("cell")["z"].nunique(), z_integrity=tx.groupby("cell")["z_integrity"].mean())


def compute_top_bottom_similarity(adata, method, base_path, sample_col="sample", z_integrity_threshold=0.7, groups=None,
                                  celltype_col="cell_type_revised", **kwargs):
    """Top-bottom similarity of a method's cells per sample, cell size, z integrity and cell-type group.

    Fits the ``compute_metric`` contract; 2D and 3D methods. As in SegTraQ's method comparison,
    the score is the mean top-bottom similarity of the cells; the slope and R² of an ordinary
    least-squares fit of top-bottom similarity on the cell's mean z integrity show how much of it
    goes with overlapping signal (flat is better). Cells are also binned by transcripts per cell,
    since smaller cells score closer to 0, and split into low and high mean z integrity. The
    benchmark's z score is the mean over cells with low z integrity. With ``groups`` (``{group: cell
    types}`` of ``celltype_col``, e.g. ``_constants.celltype_groups``), each group is also scored separately.

    Returns:
        DataFrame with one row per sample, group, transcripts bin and z integrity group (each including all).
        Columns: n_cells, scored_pct, mean_tbs, median_tbs, significant_pct (p < 0.05 among scored
        cells), median_transcripts, mean_z_integrity, slope, r_squared.
    """
    df = top_bottom_similarity_per_cell(adata, method, base_path, sample_col=sample_col, **kwargs).dropna(subset=["n_transcripts"])
    df["sample"] = adata.obs[sample_col].astype(str).reindex(df.index).to_numpy()
    size = pd.cut(df["n_transcripts"], [0, 50, 100, 200, np.inf], labels=["<50", "50-100", "100-200", ">200"])
    z_group = pd.cut(df["z_integrity"], [-np.inf, z_integrity_threshold, np.inf], right=False, labels=["low", "high"])
    every = pd.Series(True, index=df.index)
    cell_types = adata.obs[celltype_col].reindex(df.index) if groups else None
    selections = [
        {"all": every} | {g: cell_types.isin(types) for g, types in (groups or {}).items()},
        {"all": every} | {b: size == b for b in size.cat.categories},
        {"all": every} | {z: z_group == z for z in z_group.cat.categories},
    ]
    rows = []
    for (group, a), (bin_, b), (z, c) in itertools.product(*(sel.items() for sel in selections)):
        for sample, s in df[a & b & c].groupby("sample"):
            scored = s.dropna(subset=["top_bottom_similarity"])
            fit = scored.dropna(subset=["z_integrity"])
            lr = scipy.stats.linregress(fit["z_integrity"], fit["top_bottom_similarity"]) if len(fit) > 2 else None
            rows.append({"sample": sample, "group": group, "transcripts": bin_, "z_integrity": z, "n_cells": len(s),
                         "scored_pct": 100 * len(scored) / len(s), "mean_tbs": scored["top_bottom_similarity"].mean(),
                         "median_tbs": scored["top_bottom_similarity"].median(), "significant_pct": 100 * (scored["top_bottom_p"] < 0.05).mean(),
                         "median_transcripts": s["n_transcripts"].median(), "mean_z_integrity": s["z_integrity"].mean(),
                         "slope": lr.slope if lr else np.nan, "r_squared": lr.rvalue**2 if lr else np.nan})
    return pd.DataFrame(rows)
