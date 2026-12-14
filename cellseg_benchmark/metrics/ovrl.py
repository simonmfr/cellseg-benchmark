"""Z integrity: share of a segmentation's signal that is mixed across z.

Z integrity is ovrlpy's vertical signal integrity (VSI): per 1 µm pixel, how similar the
transcripts above and below are. Low z integrity means cells stacked in z mix their signal.
Top-bottom similarity (SegTraQ) scores the cells themselves: how similar the expression in the
top and bottom of a cell is.
"""

import logging
import os
import pathlib

import joblib
import numpy as np
import ovrlpy
import pandas as pd
import polars
import scipy.sparse
import scipy.stats
import spatialdata as sd
import yaml
from rasterio.features import rasterize
from spatialdata._io.io_shapes import _read_shapes

from .. import _constants
from .. import sdata_utils as su
from .utils import boundary_cell_ids

NPZ = "vertical_doublets_ovrlpy_output.npz"
OFFSET = 13


def compute_ovrl(
    sample: str, sample_dir: str, data_dir: str, logger: logging.Logger = None, **kwargs
) -> None:
    """Compute ovrlpy output.

    Args:
        sample: name of sample
        sample_dir: Sample directory
        data_dir: Directory to transcript .csv.
        logger: logging.Logger instance.

    Returns:
        None
    """
    if not os.path.exists(
        os.path.join(sample_dir, NPZ)
    ):
        coords_df = pd.read_csv(
            os.path.join(data_dir, "detected_transcripts.csv"), index_col=0
        )
        if "global_x" in coords_df.columns and "global_y" in coords_df.columns:
            if logger is not None:
                logger.info("Basing ovrlpy on global_x, global_y and global_z columns.")
            coords_df = coords_df[["gene", "global_x", "global_y", "global_z"]].rename(
                columns={"global_x": "x", "global_y": "y", "global_z": "z"}
            )
        else:
            if logger is not None:
                logger.info("Basing ovrlpy on x, y and global_z columns.")
            coords_df = coords_df[["gene", "x", "y", "global_z"]].rename(columns={"global_z": "z"})
        run_ovrlpy(sample, coords_df, sample_dir)
    else:
        if logger is not None:
            logger.warning(f"Ovrlpy output exists, skipping ovrlpy run for {sample}")
        else:
            print("Ovrlpy output exists, skipping ovrlpy run.")


def run_ovrlpy(
    sample_name: str,
    coordinate_df: pd.DataFrame | polars.DataFrame,
    data_dir: str,
    logger: logging.Logger = None,
) -> None:
    """Processes MERSCOPE sample using ovrlpy to detect vertical doublets.

    Reads transcript coordinates, runs ovrlpy analysis,
    and saves the integrity and signal matrices as a compressed .npz file.

    Args:
        sample_name: Name of the MERSCOPE sample.
        coordinate_df: Coordinate DataFrame of transcript coordinates.
        data_dir: Base directory to save output files.
        logger: logging.Logger instance.

    Returns:
        None
    """
    n_workers = os.cpu_count()

    if logger:
        logger.info(f"[{sample_name}] Starting analysis...")
    else:
        print(f"[{sample_name}] Starting analysis...")

    ovrlpy_obj = ovrlpy.Ovrlp(coordinate_df, n_workers=n_workers, random_state=42)
    ovrlpy_obj.analyse()

    output_path = os.path.join(data_dir, NPZ)
    np.savez_compressed(
        output_path, integrity=ovrlpy_obj.integrity_map, signal=ovrlpy_obj.signal_map
    )

    if logger:
        logger.info(
            f"[{sample_name}] Analysis complete. Results saved to: data_dir/vertical_doublets_ovrlpy_output.npz"
        )
    else:
        print(
            f"[{sample_name}] Analysis complete. Results saved to: data_dir/vertical_doublets_ovrlpy_output.npz"
        )


def load_z_integrity_maps(sample, base_path):
    """Z integrity and signal maps of one sample, plus the micron to map pixel shift.

    A micron coordinate (x, y) lies in map pixel (row, col) = floor(y + shift[1]), floor(x + shift[0]).
    """
    npz = np.load(pathlib.Path(base_path) / "samples" / sample / NPZ)
    tf = np.loadtxt(pathlib.Path(_sample_path(sample, base_path), "images", "micron_to_mosaic_pixel_transform.csv"))
    shift = tf[[0, 1], 2] / tf[[0, 1], [0, 1]] - OFFSET
    return npz["integrity"], npz["signal"], shift


def _sample_path(sample, base_path):
    """MERSCOPE output folder of a sample."""
    return yaml.safe_load(open(pathlib.Path(base_path) / "misc" / "sample_metadata.yaml"))[sample]["path"]


def _cells(sample, method, cell_ids, shift, base_path):
    """Outlines of the given cells in map pixel coordinates, indexed by cell id."""
    sdata = sd.read_zarr(pathlib.Path(base_path) / "samples" / sample / "sdata_z3.zarr", selection=("shapes",))
    cells = sd.transform(sdata[f"boundaries_{method}"], to_coordinate_system="micron")
    if "radius" in cells:
        cells.geometry = cells.geometry.buffer(cells["radius"])
    geoms = cells.geometry.translate(*shift)
    geoms.index = pd.Index((cells["cell_id"] if "cell_id" in cells else cells.index.to_series()).astype(str))
    cell_ids = pd.Index(cell_ids).astype(str)
    stripped = cell_ids.str.replace(r"-\d+$", "", regex=True)
    key = pd.Index(np.where(cell_ids.isin(geoms.index), cell_ids, stripped))
    to_obs = dict(zip(key, cell_ids))
    out = geoms[geoms.index.isin(key) & ~(geoms.is_empty | geoms.isna())]
    out.index = out.index.map(to_obs)
    return out


def compute_z_integrity(
    adata,
    method,
    base_path,
    sample_col="sample",
    signal_thresholds=(1, 2, 3),
    z_integrity_thresholds=(0.6, 0.7, 0.8),
    groups=None,
    celltype_col="cell_type_revised",
    **kwargs,
):
    """Share of signal with low z integrity inside a method's cells, per sample.

    Pools all pixels inside the outlines of the cells in ``adata`` (the union of
    footprints), keeps pixels with ovrlpy signal above the signal threshold, and
    reports the percentage with z integrity below the z integrity threshold. Pooling
    makes the score independent of how a region is split into cells; lower is better.
    Coverage is the share of all signal pixels inside the outlines. Fits the
    ``compute_metric`` contract; 3D methods are skipped. With ``groups``, each group's
    cells are scored separately instead of all cells; where cells of different groups
    overlap, a pixel counts for the cell drawn last.

    Args:
        adata: Integrated AnnData for one method; needs ``sample_col`` in ``.obs``.
        method: Segmentation method name.
        base_path: Benchmark base directory.
        sample_col: ``.obs`` column holding the sample names.
        signal_thresholds: Minimum ovrlpy signal of a pixel to count.
        z_integrity_thresholds: Z integrity below which a pixel counts as low.
        groups: Optional ``{group: cell types}``, e.g. ``_constants.celltype_groups``.
        celltype_col: ``.obs`` column holding the cell types, used with ``groups``.
        **kwargs: Extra keyword arguments from the metric runner (ignored).

    Returns:
        DataFrame with one row per sample and threshold pair (and group), plus ``all_samples``
        rows with the mean over samples. Columns: sample, signal_threshold,
        z_integrity_threshold, n_cells, coverage_pct, mean_z_integrity, low_z_integrity_pct.
    """
    if any(method.startswith(p) for p in _constants.methods_3D):
        return None
    rows = []
    for sample, obs in adata.obs.groupby(sample_col, observed=True):
        integrity, signal, shift = load_z_integrity_maps(sample, base_path)
        cells = _cells(sample, method, obs.index, shift, base_path)
        if groups is None:
            masks = {None: (rasterize(((g, 1) for g in cells), out_shape=integrity.shape, dtype=np.uint8) > 0, cells.index.nunique())}
        else:
            code = obs[celltype_col].map({t: i for i, types in enumerate(groups.values(), 1) for t in types}).reindex(cells.index)
            shapes = [(g, int(k)) for g, k in zip(cells, code) if pd.notna(k)]
            lab = rasterize(shapes, out_shape=integrity.shape, dtype=np.uint8) if shapes else np.zeros(integrity.shape, np.uint8)
            masks = {name: (lab == i, code[code == i].index.nunique()) for i, name in enumerate(groups, 1)}
        for group, (inside, n_cells) in masks.items():
            for s in signal_thresholds:
                tissue = signal > s
                vals = integrity[inside & tissue]
                for z in z_integrity_thresholds:
                    rows.append({"sample": sample, "signal_threshold": s, "z_integrity_threshold": z, "n_cells": n_cells,
                                 "coverage_pct": 100 * vals.size / tissue.sum(), "mean_z_integrity": vals.mean() if vals.size else np.nan,
                                 "low_z_integrity_pct": 100 * (vals < z).mean() if vals.size else np.nan} | ({"group": group} if groups else {}))
    df = pd.DataFrame(rows)
    keys = ["signal_threshold", "z_integrity_threshold"] + (["group"] if groups else [])
    mean = df.groupby(keys, as_index=False).mean(numeric_only=True).assign(sample="all_samples")
    return pd.concat([df, mean[df.columns]], ignore_index=True)


def low_z_integrity_per_cell(adata, method, base_path, sample_col="sample", signal_threshold=2, z_integrity_threshold=0.7):
    """Per cell, the share of its signal pixels with low z integrity.

    Used to check that cells with low z integrity carry mixed signal (e.g. more
    markers of other cell types). Where outlines overlap, a pixel counts for the
    cell drawn last.

    Returns:
        Series indexed like ``adata.obs`` (NaN for cells without signal pixels).
    """
    out = []
    for sample, obs in adata.obs.groupby(sample_col, observed=True):
        integrity, signal, shift = load_z_integrity_maps(sample, base_path)
        cells = _cells(sample, method, obs.index, shift, base_path)
        labels = rasterize(zip(cells, range(1, len(cells) + 1)), out_shape=integrity.shape, dtype=np.int32)
        on = (labels > 0) & (signal > signal_threshold)
        n = np.bincount(labels[on], minlength=len(cells) + 1)[1:]
        low = np.bincount(labels[on], weights=integrity[on] < z_integrity_threshold, minlength=len(cells) + 1)[1:]
        counts = pd.DataFrame({"low": low, "n": n}, index=cells.index).groupby(level=0).sum()
        out.append(counts["low"] / counts["n"].replace(0, np.nan))
    return pd.concat(out).reindex(adata.obs.index.astype(str))


def low_z_integrity_per_gene(sample, base_path, signal_threshold=2, z_integrity_threshold=0.7):
    """Per gene, the number of transcripts on signal pixels and how many have low z integrity.

    Segmentation free: uses only the transcripts and the ovrlpy maps of one sample.

    Returns:
        DataFrame with columns gene, n, n_low.
    """
    integrity, signal, shift = load_z_integrity_maps(sample, base_path)
    tx = pd.read_csv(pathlib.Path(_sample_path(sample, base_path), "detected_transcripts.csv"))
    x, y = ("global_x", "global_y") if "global_x" in tx else ("x", "y")
    c = np.floor(tx[x].to_numpy() + shift[0]).astype(int)
    r = np.floor(tx[y].to_numpy() + shift[1]).astype(int)
    ok = (r >= 0) & (r < integrity.shape[0]) & (c >= 0) & (c < integrity.shape[1])
    ok[ok] = signal[r[ok], c[ok]] > signal_threshold
    df = pd.DataFrame({"gene": tx["gene"].to_numpy()[ok], "low": integrity[r[ok], c[ok]] < z_integrity_threshold})
    return df.groupby("gene")["low"].agg(n="size", n_low="sum").reset_index()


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


def compute_top_bottom_similarity(adata, method, base_path, sample_col="sample", **kwargs):
    """Top-bottom similarity of a method's cells per sample and cell size, and its slope over z integrity.

    Fits the ``compute_metric`` contract; 2D and 3D methods. As in SegTraQ's method comparison,
    the score is the mean top-bottom similarity of the cells; the slope and R² of an ordinary
    least-squares fit of top-bottom similarity on the cell's mean z integrity show how much of it
    goes with overlapping signal (flat is better). Cells are also binned by transcripts per cell,
    since smaller cells score closer to 0.

    Returns:
        DataFrame with one row per sample and transcripts bin (including all). Columns: n_cells,
        scored_pct, mean_tbs, median_tbs, significant_pct (p < 0.05 among scored cells),
        median_transcripts, slope, r_squared.
    """
    df = top_bottom_similarity_per_cell(adata, method, base_path, sample_col=sample_col, **kwargs).dropna(subset=["n_transcripts"])
    df["sample"] = adata.obs[sample_col].astype(str).reindex(df.index).to_numpy()
    df["transcripts"] = pd.cut(df["n_transcripts"], [0, 50, 100, 200, np.inf], labels=["<50", "50-100", "100-200", ">200"]).astype(str)
    rows = []
    for bin_ in ("<50", "50-100", "100-200", ">200", "all"):
        for sample, s in df[(df["transcripts"] == bin_) | (bin_ == "all")].groupby("sample"):
            scored = s.dropna(subset=["top_bottom_similarity"])
            fit = scored.dropna(subset=["z_integrity"])
            lr = scipy.stats.linregress(fit["z_integrity"], fit["top_bottom_similarity"]) if len(fit) > 2 else None
            rows.append({"sample": sample, "transcripts": bin_, "n_cells": len(s), "scored_pct": 100 * len(scored) / len(s),
                         "mean_tbs": scored["top_bottom_similarity"].mean(), "median_tbs": scored["top_bottom_similarity"].median(),
                         "significant_pct": 100 * (scored["top_bottom_p"] < 0.05).mean(), "median_transcripts": s["n_transcripts"].median(),
                         "slope": lr.slope if lr else np.nan, "r_squared": lr.rvalue**2 if lr else np.nan})
    return pd.DataFrame(rows)
