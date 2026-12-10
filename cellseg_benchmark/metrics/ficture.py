#!/usr/bin/env python
"""FICTURE F1 metric: agreement between FICTURE factor identity and a segmentation's cell types."""

import gc
import logging
import pathlib

import joblib
import numpy as np
import pandas as pd
import scipy.spatial as ss
import seaborn as sns
import spatialdata as sd
from matplotlib import pyplot as plt
from spatialdata._io.io_shapes import _read_shapes

from .. import _constants
from .. import ficture_utils as fu
from .. import sdata_utils as su
from . import f1_score
from .utils import clean_method_name

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s]: %(message)s")
logger = logging.getLogger("ficture_f1")


def compute_ficture_f1(
    adata,
    method,
    base_path,
    celltype_col="cell_type_revised",
    sample_col="sample",
    n_jobs=-1,
    **kwargs,
):
    """Per-cell-type F1 between FICTURE factors and a segmentation's cell types.

    Each transcript is labelled twice: with the cell type implied by its nearest
    FICTURE pixel's top factor (K1, within 5 um) and with the cell type of the
    segmentation cell it lies in. Both labels are mapped to the cell types in
    ``_constants.true_cluster`` before scoring, so labels such as Bergmann or
    Neurons-Dopa-Gaba count towards their parent, and transcripts with a label that
    is not scored (None or missing, e.g. Neurons-Other, Undefined) are dropped. Fits the
    standard ``compute_metric`` contract and scores all of a method's samples
    in parallel.

    Args:
        adata: Integrated AnnData for one method; needs ``sample_col`` and ``celltype_col`` in ``.obs``.
        method: Segmentation method name.
        base_path: Benchmark base directory.
        celltype_col: ``.obs`` column holding the segmentation cell types.
        sample_col: ``.obs`` column holding the sample names.
        n_jobs: Parallel workers over samples.
        **kwargs: Extra keyword arguments from the metric runner (ignored).

    Returns:
        DataFrame with one row per (sample, cell type) plus pooled ``all_samples`` rows.
        Columns: sample, cell_type, tp, fp, fn, precision, recall, f1. Besides one row
        per cell type, each sample block has four summary rows: f1_micro_all, f1_macro_all,
        f1_micro_vascular, f1_macro_vascular (micro = pooled counts, macro = mean of
        per-type f1; vascular = ECs/Pericytes/SMCs/VLMCs).
    """
    obs = adata.obs[[sample_col, celltype_col]].set_axis(boundary_ids(adata.obs_names, method))

    samples = obs[sample_col].unique().tolist()
    per_sample = joblib.Parallel(n_jobs=n_jobs, verbose=10)(
        joblib.delayed(_labelled_transcripts)(
            sample,
            obs.loc[obs[sample_col] == sample, celltype_col],
            method,
            base_path,
        )
        for sample in samples
    )

    labels = {sample: df for sample, df in per_sample if not df.empty}
    if not labels:
        logger.warning(f"No FICTURE F1 results for method '{method}'.")
        return pd.DataFrame()

    labels["all_samples"] = pd.concat(labels.values(), ignore_index=True)
    results = []
    for sample, df in labels.items():
        report = f1_score.compute_f1(df["ficture"], df["segmentation"]).reset_index()

        # micro (pooled counts) and macro (mean per-type f1), over all types and vascular only
        vascular = report[report["cell_type"].isin(_constants.vascular_celltypes)]
        summary = []
        for name, sub in [("all", report), ("vascular", vascular)]:
            tp, fp, fn = sub[["tp", "fp", "fn"]].sum()
            summary.append(
                {
                    "cell_type": f"f1_micro_{name}",
                    "tp": tp,
                    "fp": fp,
                    "fn": fn,
                    "precision": tp / (tp + fp) if tp + fp else 0.0,
                    "recall": tp / (tp + fn) if tp + fn else 0.0,
                    "f1": 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else 0.0,
                }
            )
            summary.append(
                {
                    "cell_type": f"f1_macro_{name}",
                    "f1": sub["f1"].mean() if len(sub) else 0.0,
                }
            )
        summary = pd.DataFrame(summary)

        report = pd.concat([report, summary], ignore_index=True)
        report.insert(0, "sample", sample)
        results.append(report)
    return pd.concat(results, ignore_index=True)


def _transcript_factors(sample, base_path):
    """Nearest FICTURE top-factor (K1, within 5 um) per transcript for one sample.

    Method-independent, so computed once and cached next to the FICTURE output as
    ``ficture_transcript_factors.parquet`` (columns: x, y, factor; factor -1 = no
    pixel within 5 um). Reused across all segmentation methods; recomputed if FICTURE
    was rerun after the cache was written.

    Raises:
        FileNotFoundError: If the sample has no FICTURE output.
    """
    cache = (
        pathlib.Path(base_path)
        / "samples"
        / sample
        / "results"
        / "Ficture"
        / "ficture_transcript_factors.parquet"
    )
    pixel_file = fu.find_ficture_output(sample, base_path)  # raises if missing
    if cache.exists() and cache.stat().st_mtime > pathlib.Path(pixel_file).stat().st_mtime:
        logger.info(f"[{sample}] loading cached transcript factors")
        return pd.read_parquet(cache)

    logger.info(f"[{sample}] computing transcript factors (no or outdated cache)")
    sdata = sd.read_zarr(
        pathlib.Path(base_path) / "samples" / sample / "sdata_z3.zarr",
        selection=("points",),
    )
    transcripts = sdata[f"{sample}_transcripts"][["x", "y"]].compute()
    transcripts.attrs = {}
    del sdata

    meta = fu.parse_metadata(pixel_file)
    pixels = fu.read_ficture_pixels(pixel_file, usecols=["X", "Y", "K1"])
    xy = np.column_stack(
        [
            pixels["X"].to_numpy("float64") / float(meta["SCALE"]) + float(meta["OFFSET_X"]),
            pixels["Y"].to_numpy("float64") / float(meta["SCALE"]) + float(meta["OFFSET_Y"]),
        ]
    )
    k1 = pixels["K1"].to_numpy()
    del pixels
    distance, nearest = ss.cKDTree(xy).query(
        transcripts[["x", "y"]].to_numpy(), k=1, distance_upper_bound=5
    )
    del xy
    within = np.isfinite(distance)
    factor = np.full(len(transcripts), -1)
    factor[within] = k1[nearest[within]]

    # downcast to shrink the cache
    transcripts["x"] = transcripts["x"].astype("float32")
    transcripts["y"] = transcripts["y"].astype("float32")
    transcripts["factor"] = factor.astype("int8")
    transcripts.to_parquet(cache, compression="zstd", compression_level=3)
    return transcripts


def boundary_ids(obs_names, method):
    """Boundary cell ids from obs names: the cell_id (first 10 chars) plus an AnnData suffix; Baysor denovo and SIS differ."""
    ids = pd.Index(obs_names).astype(str)
    if method in ["Baysor_2D_denovo", "Baysor_3D_denovo"]:
        return ids.str.extract(r"^(cell_\d+|[^_]+)", expand=False)
    if method.startswith("SIS") or ids.str.fullmatch(r"\d+").all():
        return ids
    return ids.str.slice(0, 10)


def _labelled_transcripts(sample, celltypes, method, base_path, gene=False):
    """Return per-transcript canonical labels (ficture, segmentation) for one sample; gene=True adds each transcript's gene."""
    try:
        transcripts = _transcript_factors(sample, base_path)
    except FileNotFoundError:
        logger.warning(f"[{sample}] no FICTURE output; skipping.")
        return sample, pd.DataFrame(columns=["ficture", "segmentation"])

    boundaries = sd.transform(
        _read_shapes(pathlib.Path(base_path) / "samples" / sample / "sdata_z3.zarr" / "shapes" / f"boundaries_{method}"),
        to_coordinate_system="micron",
    ).copy()

    ids = boundaries["cell_id"] if "cell_id" in boundaries.columns else boundaries.index
    boundaries["cell"] = pd.Index(ids).astype(str)

    # Observed label: segmentation cell type of the polygon each transcript lies in -> canonical.
    # 3D methods have one polygon per z plane: match transcripts to polygons of their own plane.
    is_3d = any(method.startswith(p) for p in _constants.methods_3D)
    if is_3d or gene:
        points = sd.read_zarr(pathlib.Path(base_path) / "samples" / sample / "sdata_z3.zarr", selection=("points",))[f"{sample}_transcripts"]
        for col in ["z"] * is_3d + ["gene"] * gene:
            transcripts[col] = points[col].compute().astype(str if col == "gene" else float).to_numpy()
        del points
    if is_3d:
        z_col = next((c for c in ("ZIndex", "layer", "z_plane") if c in boundaries.columns), None)
        if z_col is None:
            raise ValueError(f"[{sample}/{method}] 3D boundaries have no ZIndex, layer or z_plane column")
        plane = boundaries[z_col].astype(float)
        transcripts = pd.concat([
            su.assign_points_to_polygons(t, boundaries[plane == z], polygon_id_col="cell", output_col="cell")
            for z, t in transcripts.groupby("z")
        ])
    else:
        transcripts = su.assign_points_to_polygons(
            transcripts, boundaries, polygon_id_col="cell", output_col="cell"
        )
    del boundaries
    if not np.intersect1d(
        transcripts["cell"].dropna().unique(), celltypes.index.to_numpy()
    ).size:
        raise ValueError(
            f"[{sample}/{method}] no cell-id overlap between boundaries and obs"
        )
    labels = pd.DataFrame(
        {
            "ficture": transcripts["factor"]
            .map(fu.factor_cell_types(fu.find_ficture_output(sample, base_path)))
            .to_numpy(),
            "segmentation": transcripts["cell"]
            .map(dict(celltypes))
            .map(_constants.true_cluster)
            .to_numpy(),
        }
        | ({"gene": transcripts["gene"].to_numpy()} if gene else {})
    ).dropna()

    del transcripts
    gc.collect()
    return sample, labels

def plot_ficture_f1(
        cohort,
        celltype_plots = False,
        show = True
):
    """Plot ficture F1 scores.

    Plots one plot per method showing cell-type specific F1 scores (if celltype_plots = True),
    one plot summarising micro and macro scores for each method, and one plot showing cell-type
    specific F1 scores across methods.
    """
    results_file = (
            pathlib.Path(_constants.BASE_PATH)
            / "metrics"
            / cohort
            / "ficture"
            / f"ficture_f1.csv"
    )

    plot_path = results_file.parent / "plots"
    plot_path.mkdir(parents=True, exist_ok=True)

    scores_df = pd.read_csv(results_file, index_col=0)

    if celltype_plots:
        scores_df_short = scores_df[scores_df['sample'] != "all_samples"]
        for method, results in scores_df_short.groupby("method"):
            results = results[results['cell_type'].isin(_constants.cell_type_colors.keys())]
            mean_results = (
                results.groupby(["sample", "cell_type"])
                .mean("f1")
                .reset_index()
            )
            order = (
                mean_results.groupby("cell_type")["f1"].mean().sort_values().index
            )
            pal = {ct: _constants.cell_type_colors[ct] for ct in order}
            fig = plt.figure(figsize=(10, 5))
            ax = sns.boxplot(
                data=mean_results,
                x="cell_type",
                y="f1",
                hue="cell_type",
                palette=pal,
                legend=True,
                order=order
            )
            sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
            plt.xticks(rotation=45, ha="right")
            plt.ylabel("F1 Score")
            plt.ylim(0, 1)
            plt.title(f"Ficture F1 Score Distribution per Cell Type for {method}")
            plt.tight_layout()

            if show:
                plt.show()
            fig.savefig(
                plot_path / f"ficture_f1_{method}_cell_type_distribution.png",
                bbox_inches="tight",
            )
            plt.show()

    results = scores_df[(scores_df['sample'] != "all_samples") & (scores_df['cell_type'] == "f1_macro_all")]
    mean_results = (
        results.groupby(["sample", "method"])
        .mean("f1")
        .reset_index()
    )
    order = (
        mean_results.groupby("method")["f1"].mean().sort_values().index
    )
    pal = {clean_method_name(mtd): _constants.method_colors[mtd] for mtd in order}
    order = [clean_method_name(mtd) for mtd in order]
    mean_results['method'] = mean_results['method'].map(clean_method_name)
    fig = plt.figure(figsize=(10, 5))
    ax = sns.boxplot(
        data=mean_results,
        x="method",
        y="f1",
        hue="method",
        palette=pal,
        legend=True,
        order=order
    )
    sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("F1 Score")
    plt.ylim(0, 1)
    plt.title(f"Ficture macro F1 Score Distribution")
    plt.tight_layout()

    if show:
        plt.show()
    fig.savefig(
        plot_path / f"ficture_f1_macro_score.png",
        bbox_inches="tight",
    )
    plt.show()

    results = scores_df[(scores_df['sample'] != "all_samples") & (scores_df['cell_type'] == "f1_micro_all")]
    mean_results = (
        results.groupby(["sample", "method"])
        .mean("f1")
        .reset_index()
    )
    order = (
        mean_results.groupby("method")["f1"].mean().sort_values().index
    )
    pal = {clean_method_name(mtd): _constants.method_colors[mtd] for mtd in order}
    order = [clean_method_name(mtd) for mtd in order]
    mean_results['method'] = mean_results['method'].map(clean_method_name)
    fig = plt.figure(figsize=(10, 5))
    ax = sns.boxplot(
        data=mean_results,
        x="method",
        y="f1",
        hue="method",
        palette=pal,
        legend=True,
        order=order
    )
    sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("F1 Score")
    plt.ylim(0, 1)
    plt.title(f"Ficture micro F1 Score Distribution")
    plt.tight_layout()
    if show:
        plt.show()
    fig.savefig(
        plot_path / f"ficture_f1_micro_score.png",
        bbox_inches="tight",
    )
    plt.show()

    results = scores_df[
        (scores_df['sample'] == "all_samples") & (scores_df['cell_type'].isin(_constants.cell_type_colors.keys()))]
    mean_results = (
        results.groupby(["method", "cell_type"])
        .mean("f1")
        .reset_index()
    )
    order = (
        mean_results.groupby("cell_type")["f1"].mean().sort_values().index
    )
    pal = {ct: _constants.cell_type_colors[ct] for ct in order}
    fig = plt.figure(figsize=(10, 5))
    ax = sns.boxplot(
        data=mean_results,
        x="cell_type",
        y="f1",
        hue="cell_type",
        palette=pal,
        legend=True,
        order=order
    )
    sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("F1 Score")
    plt.ylim(0, 1)
    plt.title(f"Ficture F1 Score Distribution per Cell Type for all methods")
    plt.tight_layout()
    if show:
        plt.show()
    fig.savefig(
        plot_path / f"ficture_f1_all_cell_type_distribution.png",
        bbox_inches="tight",
    )
    plt.show()