"""Segmentation crops: find candidate regions and plot cell boundaries of methods in a region."""

from functools import cache
from pathlib import Path

import anndata as ad
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import spatialdata as sd
import spatialdata_plot  # noqa: F401
from matplotlib.colors import LinearSegmentedColormap, to_hex, to_rgb
from scipy.spatial import cKDTree

from . import _constants
from . import ficture_utils as fu

dapi_cmap = LinearSegmentedColormap.from_list("dapi", ["white", "#4747ff"])


def _adata_path(sample, method):
    return Path(_constants.BASE_PATH) / "analysis" / sample.split("_")[0] / method / "adatas/adata_integrated.h5ad.gz"


def find_candidates(cohort, exclude=(), tile=70, n=8, ref="vpt_3D_DAPI_PolyT", regions=("CTX_1", "CTX_2")):
    """Densest tiles by ref cell count, fully inside regions with all 8 neighbours; at most 2 per sample, 4 tiles apart."""
    with h5py.File(_adata_path(cohort, ref)) as f:
        cells = pd.DataFrame(f["obsm/spatial"][:], columns=["x", "y"],
                             index=np.asarray(ad.io.read_elem(f["obs"][f["obs"].attrs["_index"]])).astype(str)).assign(
            sample=np.asarray(ad.io.read_elem(f["obs/sample"])).astype(str))
    cells["region"] = pd.read_csv(_adata_path(cohort, ref).parents[1] / "brain_regions.csv", index_col=0).brain_region.rename(index=str).reindex(cells.index).isin(regions)
    cells = cells[~cells["sample"].isin(exclude)]
    tiles = (cells.assign(x0=cells.x // tile * tile, y0=cells.y // tile * tile)
             .groupby(["sample", "x0", "y0"]).agg(n=("region", "size"), region=("region", "mean")).reset_index())
    full = set(tiles.loc[(tiles.n >= tiles.n.median()) & (tiles.region == 1), ["sample", "x0", "y0"]].itertuples(index=False, name=None))
    tiles = tiles[[all((s, x + dx * tile, y + dy * tile) in full for dx in (-1, 0, 1) for dy in (-1, 0, 1))
                   for s, x, y in tiles[["sample", "x0", "y0"]].itertuples(index=False)]]
    picked = []
    for r in tiles.sort_values("n", ascending=False).itertuples():
        same = [p for p in picked if p.sample == r.sample]
        if len(same) < 2 and all(np.hypot(r.x0 - p.x0, r.y0 - p.y0) >= 4 * tile for p in same):
            picked.append(r)
        if len(picked) == n:
            break
    assert picked, f"no dense tiles fully inside {regions}; check brain_regions.csv labels and index"
    return pd.DataFrame(picked).drop(columns="Index")


def _av_path(cohort, method):
    """AV scores and positions of vascular cells, written by notebooks/script_setup/test-av-zonation.ipynb."""
    return _adata_path(cohort, method).with_name("av_scores.csv")


def find_zonation_candidates(cohort, method, tile=200, n=8):
    """Tiles that show the arteriole -> capillary -> venule continuum: SMCs present and ECs from all AV thirds.

    Score = geometric mean of arterial (AV < 1/3), capillary and venous (AV > 2/3) EC counts; at most 2 per sample, 3 tiles apart.
    """
    v = pd.read_csv(_av_path(cohort, method), index_col=0)
    v = v.assign(x0=v.x // tile * tile, y0=v.y // tile * tile, third=pd.cut(v.av, [0, 1 / 3, 2 / 3, 1], labels=["arterial", "capillary", "venous"], include_lowest=True))
    key = [v["sample"], v.x0, v.y0]
    tiles = pd.crosstab(key, v.cell_type).reindex(columns=["SMCs", "Pericytes"], fill_value=0).join(pd.crosstab(key, v.third.astype(str)).reindex(columns=["arterial", "capillary", "venous"], fill_value=0)).fillna(0)
    tiles["score"] = (tiles.arterial * tiles.capillary * tiles.venous) ** (1 / 3) * (tiles.SMCs > 0)
    tiles = tiles[tiles.score > 0]
    picked = []
    for r in tiles.reset_index().sort_values("score", ascending=False).itertuples():
        same = [p for p in picked if p.sample == r.sample]
        if len(same) < 2 and all(np.hypot(r.x0 - p.x0, r.y0 - p.y0) >= 3 * tile for p in same):
            picked.append(r)
        if len(picked) == n:
            break
    return pd.DataFrame(picked).drop(columns="Index").assign(size=tile)


@cache
def _av_scores(sample, method):
    v = pd.read_csv(_av_path(sample.split("_")[0], method), index_col=0)
    return v.loc[v["sample"] == sample, "av"].rename(index=str)


@cache
def _cell_types(sample, method, vascular=False):
    """cell_type_revised, or with vascular=True overridden by cell_type_vascular where available."""
    def read(path, col):
        with h5py.File(path) as f:
            mask = ad.io.read_elem(f["obs/sample"]) == sample
            ids = pd.Index(ad.io.read_elem(f["obs"][f["obs"].attrs["_index"]]))[mask]
            return pd.Series(np.asarray(ad.io.read_elem(f[f"obs/{col}"]))[mask].astype(str), index=ids)
    ct = read(_adata_path(sample, method), "cell_type_revised")
    vpath = _adata_path(sample, method).with_name("adata_vascular_subset.h5ad.gz")
    if vascular and vpath.exists():
        ct.update(read(vpath, "cell_type_vascular"))
    return ct.index, ct.to_numpy()


def draw(ax, sdata, sample, method, box, style="outlines", qc="post", lw=0.4):
    """Draw one method in box (xmin, ymin, size in µm) as outlines on DAPI, filled cell types ("celltypes", or "vascular" with vascular subtyping labels), outlines on FICTURE transcripts, or "zonation" (ECs by AV score, mural cells by type).

    qc="both" adds QC-removed cells as grey outlines.
    """
    xlim, ylim = (box[0], box[0] + box[2]), (box[1], box[1] + box[2])
    crop = sd.SpatialData.init_from_elements({k: sd.bounding_box_query(
        sdata[k], axes=["x", "y"], min_coordinate=[xlim[0], ylim[0]], max_coordinate=[xlim[1], ylim[1]],
        target_coordinate_system="micron") for k in [f"{sample}_z3", f"boundaries_{method}"]})
    if style == "outlines":
        crop.pl.render_images(f"{sample}_z3", channel="DAPI", cmap=dapi_cmap, colorbar=False, scale="full").pl.show(
            coordinate_systems="micron", ax=ax, title="")
    if style == "transcripts":
        t = pd.read_parquet(Path(_constants.BASE_PATH) / "samples" / sample / "results/Ficture/ficture_transcript_factors.parquet",
                            columns=["x", "y", "factor"],
                            filters=[("x", ">=", xlim[0]), ("x", "<=", xlim[1]), ("y", ">=", ylim[0]), ("y", "<=", ylim[1])])
        ct = t.factor.map(fu.factor_cell_types(fu.find_ficture_output(sample, _constants.BASE_PATH)))
        ax.scatter(t.x, t.y, s=1.5 * lw, c=ct.map(_constants.cell_type_colors).fillna("#d9d9d9"), lw=0, alpha=0.6, rasterized=True)
    g = sd.transform(crop[f"boundaries_{method}"], to_coordinate_system="micron")
    if method.startswith(tuple(_constants.methods_3D)):
        g = g.reset_index(drop=True)[["cell_id", "geometry"]].dissolve("cell_id")
    gi = g.index.astype(str)
    ids, ct = _cell_types(sample, method, style in ("vascular", "zonation"))
    key = ids.where(ids.isin(gi), ids.str.rsplit("-", n=1).str[0])
    ct = pd.Series(ct, index=key)
    ct = ct[~ct.index.duplicated()].reindex(gi).to_numpy()
    if style in ("celltypes", "vascular", "zonation"):
        fill = pd.Series(ct).map(_constants.cell_type_colors).fillna("#e0e0e0").to_numpy()
        if style == "zonation":  # ECs by AV score (coolwarm), pericytes and SMCs by type, other cells grey
            av = pd.Series(_av_scores(sample, method).reindex(ids).to_numpy(), index=key)
            av = av[~av.index.duplicated()].reindex(gi).to_numpy()
            fill = np.where(np.isin(ct, ["Pericytes", "SMCs"]), fill, "#e0e0e0").astype(object)
            fill[~np.isnan(av)] = [to_hex(c) for c in plt.cm.coolwarm(av[~np.isnan(av)])]
        order = np.argsort(-g.area.to_numpy())
        g.iloc[order].plot(ax=ax, aspect=None, color=fill[order].tolist(), lw=0.4, edgecolor=[tuple(0.7 * v for v in to_rgb(c)) for c in fill[order]])
    else:
        kept = pd.notna(ct)
        if style == "transcripts":
            g[kept].boundary.plot(ax=ax, aspect=None, color="white", lw=3 * lw)
        g[kept].boundary.plot(ax=ax, aspect=None, color="black", lw=1.2 * lw if style == "transcripts" else lw)
        if qc == "both":
            g[~kept].buffer(-(1.2 * lw if style == "transcripts" else lw) / 4 * box[2] / (ax.get_position().width * ax.figure.get_figwidth() * 72)).boundary.plot(
                ax=ax, aspect=None, color="0.5", lw=(1.2 * lw if style == "transcripts" else lw) / 2)
    ax.plot([xlim[1] - 30, xlim[1] - 5], [ylim[1] - 5] * 2, color="k", lw=3 * lw, solid_capstyle="butt")
    ax.set(xlim=xlim, ylim=(ylim[1], ylim[0]), aspect="equal")
    ax.axis("off")


@cache
def _ficture_pixels(sample):
    """FICTURE pixels in µm with the cell type of their top factor (as scored in FICTURE F1), cached as parquet next to the pixel file."""
    f = Path(fu.find_ficture_output(sample, _constants.BASE_PATH))
    cache = f.parent.parent / "ficture_pixels.parquet"
    if cache.exists() and cache.stat().st_mtime > f.stat().st_mtime:
        return pd.read_parquet(cache)
    meta = fu.parse_metadata(f)
    p = fu.read_ficture_pixels(f, usecols=["X", "Y", "K1"])
    p = pd.DataFrame({"x": (p.X / float(meta["SCALE"]) + float(meta["OFFSET_X"])).astype("float32"),
                      "y": (p.Y / float(meta["SCALE"]) + float(meta["OFFSET_Y"])).astype("float32"),
                      "cell_type": p.K1.map(fu.factor_cell_types(str(f))).astype("category")})
    p.to_parquet(cache)
    return p


def ficture_image(sample, box=None, res=1.0, fill=5):
    """RGB image of the FICTURE map in box (xmin, ymin, size in µm; None = whole section), one pixel per res µm.

    fill > 0: each image pixel takes the nearest FICTURE pixel within fill µm, as transcripts do in FICTURE F1 (5 µm).
    fill = 0: plain binning, fast for whole sections.
    """
    p = _ficture_pixels(sample)
    if box is None:
        box = (p.x.min(), p.y.min(), max(np.ptp(p.x), np.ptp(p.y)))
    x0, y0, size = box
    p = p[p.x.between(x0 - fill, x0 + size + fill, inclusive="left") & p.y.between(y0 - fill, y0 + size + fill, inclusive="left")]
    n = int(np.ceil(size / res))
    ct = pd.Categorical(p.cell_type.astype(object).fillna("other"))
    rgb = np.array([to_rgb(_constants.cell_type_colors.get(t, "#d9d9d9")) for t in ct.categories]).reshape(-1, 3)[ct.codes]
    img = np.ones((n, n, 3))
    if fill:
        g = (np.arange(n) + 0.5) * res
        d, i = cKDTree(p[["x", "y"]].to_numpy()).query(np.column_stack([np.tile(x0 + g, n), np.repeat(y0 + g, n)]), distance_upper_bound=fill)
        img.reshape(-1, 3)[np.isfinite(d)] = rgb[i[np.isfinite(d)]]
    else:
        img[((p.y - y0) / res).astype(int).clip(0, n - 1), ((p.x - x0) / res).astype(int).clip(0, n - 1)] = rgb
    return img, (x0, x0 + size, y0 + size, y0)


def vessel_masks(sample, methods, box=None, res=2.0, vascular=("ECs", "Pericytes", "SMCs")):
    """Vascular masks on a res µm grid in box (xmin, ymin, size in µm; None = whole section).

    FICTURE: grid cells whose nearest FICTURE pixel (within res µm) is vascular. Methods: raster of their vascular cells' outlines (3D: all z-planes).
    """
    from rasterio.features import rasterize
    from rasterio.transform import Affine
    from spatialdata._io.io_shapes import _read_shapes

    from .metrics.ficture import boundary_ids

    p = _ficture_pixels(sample)
    if box is None:
        box = (p.x.min(), p.y.min(), max(np.ptp(p.x), np.ptp(p.y)))
    x0, y0, size = box
    n = int(np.ceil(size / res))
    p = p[p.x.between(x0 - res, x0 + size + res) & p.y.between(y0 - res, y0 + size + res)]
    g = (np.arange(n) + 0.5) * res
    d, i = cKDTree(p[["x", "y"]].to_numpy()).query(np.column_stack([np.tile(x0 + g, n), np.repeat(y0 + g, n)]), distance_upper_bound=res)
    masks = {"FICTURE": (np.isfinite(d) & p.cell_type.isin(vascular).to_numpy()[np.minimum(i, len(p) - 1)]).reshape(n, n)}
    for m in methods:
        ids, ct = _cell_types(sample, m)
        keep = set(boundary_ids(ids[np.isin(ct, vascular)], m))
        b = sd.transform(_read_shapes(Path(_constants.BASE_PATH) / "samples" / sample / "sdata_z3.zarr/shapes" / f"boundaries_{m}"), to_coordinate_system="micron")
        b = b[np.asarray(pd.Index(b["cell_id"] if "cell_id" in b.columns else b.index).astype(str).isin(keep))].cx[x0:x0 + size, y0:y0 + size]
        geoms = [x for x in b.geometry if x is not None and not x.is_empty]
        masks[m] = rasterize(geoms, out_shape=(n, n), transform=Affine(res, 0, x0, 0, res, y0)).astype(bool) if geoms else np.zeros((n, n), bool)
    return masks, (x0, x0 + size, y0 + size, y0)


def vessels(mask):
    """Label vessels: vascular area less than ~2 grid cells apart counts as one (one dilation), labels only on vascular cells."""
    from scipy import ndimage

    lab, _ = ndimage.label(ndimage.binary_dilation(mask), structure=np.ones((3, 3)))
    return np.where(mask, lab, 0)


def plot_ficture_markers(sample, box, markers, res=1.0, fill=1, w=1.6, gap=0.05, s=1.5):
    """FICTURE map, FICTURE restricted to the marker cell types, and raw marker transcripts in box; markers: {gene: cell type}."""
    img, extent = ficture_image(sample, box, res, fill)
    shown = [to_rgb(_constants.cell_type_colors[t]) for t in set(markers.values())]
    subset = np.where(np.any([np.all(np.isclose(img, c), axis=-1) for c in shown], axis=0)[..., None], img, 1)
    x0, y0, size = box
    t = pd.read_parquet(Path(_constants.BASE_PATH) / "samples" / sample / "sdata_z3.zarr/points" / f"{sample}_transcripts/points.parquet",
                        columns=["x", "y", "gene"], filters=[("x", ">=", x0), ("x", "<", x0 + size), ("y", ">=", y0), ("y", "<", y0 + size)])
    t["gene"] = t.gene.astype(str)
    W = 3 * w + 2 * gap
    fig = plt.figure(figsize=(W, w + 0.25))
    axs = [fig.add_axes([i * (w + gap) / W, 0, w / W, w / (w + 0.25)]) for i in range(3)]
    for ax, im, title in zip(axs, [img, subset], ["FICTURE", "FICTURE, these cell types"]):
        ax.imshow(im, extent=extent, interpolation="nearest")
        ax.set_title(title, fontsize=6, pad=2)
    bg = t[~t.gene.isin(markers)]
    axs[2].scatter(bg.x, bg.y, s=0.3, c="#ececec", lw=0, rasterized=True)
    for gene, ct in markers.items():
        d = t[t.gene == gene]
        axs[2].scatter(d.x, d.y, s=s, c=_constants.cell_type_colors[ct], lw=0, rasterized=True)
    axs[2].set_title("Marker transcripts", fontsize=6, pad=2)
    for ax in axs:
        ax.plot([x0 + size - 30, x0 + size - 5], [y0 + size - 5] * 2, color="k", lw=0.6, solid_capstyle="butt")
        ax.set(xlim=(x0, x0 + size), ylim=(y0 + size, y0), aspect="equal")
        ax.axis("off")
    n = pd.Series(markers).value_counts(sort=False)
    fig.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=3, color=_constants.cell_type_colors[ct],
                                   label=f"{_constants.display_names.get(ct, ct)} ({k} marker genes)") for ct, k in n.items()],
               loc="upper left", bbox_to_anchor=((w + gap) / W, 0), frameon=False, fontsize=5, handletextpad=0.1, labelspacing=0.3, ncol=2)
    return fig


def _title(name):
    return name.replace(" (", "\n(") if "(" in name else name.replace(" ", "\n", 1)


def _qc_legend(fig, **kw):
    fig.legend(handles=[plt.Line2D([], [], color="black", lw=0.6, label="Cell boundary\n(merged across z-planes)"), plt.Line2D([], [], color="0.5", lw=0.6, label="Removed by QC"),
                        plt.Line2D([], [], color="#4747ff", ls="", marker="o", ms=3, label="DAPI\n(central z-plane)")],
               frameon=False, fontsize=6, handlelength=1.2, handletextpad=0.4, columnspacing=1, borderaxespad=0, **kw)


def plot_row(sdata, sample, methods, box, style="outlines", qc="post", w=0.9, gap=0.06):
    """One row of methods at print size."""
    W, H = len(methods) * (w + gap) - gap, w + 0.3
    fig = plt.figure(figsize=(W, H))
    for i, m in enumerate(methods):
        ax = fig.add_axes([i * (w + gap) / W, 0, w / W, w / H])
        draw(ax, sdata, sample, m, box, style, qc, lw=0.2)
        ax.set_title(_title(_constants.method_names[m]), fontsize=6, pad=4, linespacing=0.95)
    if qc == "both":
        _qc_legend(fig, loc="upper left", bbox_to_anchor=(0, 0), ncol=3)
    return fig


def plot_grid(sdata, sample, box, methods, style="outlines", qc="post", ncol=9, w=0.75, gap=0.05, title_h=0.22):
    """Methods in a grid at print size, row by row."""
    methods = [m for m in methods if f"boundaries_{m}" in sdata.shapes]
    nrow = -(-len(methods) // ncol)
    W, H = ncol * (w + gap) - gap, nrow * (w + title_h) + (0.3 if qc == "both" else 0)
    fig = plt.figure(figsize=(W, H))
    for k, m in enumerate(methods):
        i, j = divmod(k, ncol)
        ax = fig.add_axes([j * (w + gap) / W, (H - (i + 1) * (w + title_h)) / H, w / W, w / H])
        draw(ax, sdata, sample, m, box, style, qc, lw=0.2)
        ax.set_title(_title(_constants.method_names[m]), fontsize=6, pad=2, linespacing=0.95)
    if qc == "both":
        _qc_legend(fig, loc="lower center", bbox_to_anchor=(0.5, 0), ncol=3)
    return fig


def plot_sections(cells, rotate={}, width=7.08, ncol=6, s=0.1, alpha=0.7):
    """All sections at one scale and print width, rows grouped by cohort, aging sorted by age.

    cells: x, y (µm), sample, cohort, cell_type_revised, age_months. rotate: {sample: degrees clockwise}.
    ncol applies to the widest cohort; cohorts with narrower sections get more columns.
    """
    a = np.deg2rad(cells["sample"].map(rotate).fillna(0))
    x = cells.x - cells.groupby("sample").x.transform("mean")
    y = cells.y - cells.groupby("sample").y.transform("mean")
    by = cells.assign(x=x * np.cos(a) - y * np.sin(a), y=x * np.sin(a) + y * np.cos(a)).groupby("sample", sort=False)
    ext = by[["x", "y"]].agg(np.ptp).join(by[["cohort", "age_months"]].first())
    label_w, title_h = 0.15, 0.12
    k = (width - label_w) / ncol / ext.x.max()
    rows = []
    for c, e in ext.groupby("cohort", sort=False):
        n = int(ncol * ext.x.max() / e.x.max() + 1e-6)
        n = -(-len(e) // -(-len(e) // n))
        e = e.sort_values("age_months", kind="stable")
        rows += [(c, e.index[i:i + n], (width - label_w) / n, k * e.y.max()) for i in range(0, len(e), n)]
    H = sum(h + title_h for *_, h in rows) + 0.3
    fig = plt.figure(figsize=(width, H))
    top, blocks = H, {}
    for c, samples, w, h in rows:
        blocks.setdefault(c, [top])
        top -= title_h + h
        blocks[c].append(top)
        for j, sample in enumerate(samples):
            d = by.get_group(sample)
            cx, cy = (d.x.min() + d.x.max()) / 2, (d.y.min() + d.y.max()) / 2
            ax = fig.add_axes([(label_w + j * w) / width, top / H, w / width, h / H])
            ax.scatter(d.x, d.y, s=s, c=d.cell_type_revised.map(_constants.cell_type_colors).fillna("#d9d9d9"), lw=0, alpha=alpha, rasterized=True)
            ax.set(xlim=(cx - w / k / 2, cx + w / k / 2), ylim=(cy + h / k / 2, cy - h / k / 2), aspect="equal")
            age = ext.age_months[sample]
            ax.set_title(sample.split("_", 1)[1] + ("" if np.isnan(age) else f", {age:.0f} mo"), fontsize=5, pad=1)
            ax.axis("off")
    ax = fig.axes[0]
    (x0, _), (y0, _) = ax.get_xlim(), ax.get_ylim()
    ax.plot([x0, x0 + 1000], [y0, y0], color="k", lw=1, solid_capstyle="butt")
    ax.text(x0 + 500, y0 - 100, "1 mm", ha="center", va="bottom", fontsize=5)
    for c, (t, *_, b) in blocks.items():
        fig.text(0, (t + b) / 2 / H, {"aging": "Aging", "ABCAtlas": "ABC Atlas", "VizgenMouseBrain": "Vizgen"}[c], rotation=90, va="center", fontsize=6)
    fig.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=3, color=col, label=_constants.display_names.get(t, t)) for t, col in _constants.cell_type_colors.items()
                        if t in set(cells.cell_type_revised)],
               loc="lower center", ncol=8, frameon=False, fontsize=5, handletextpad=0.1, columnspacing=0.8, labelspacing=0.3)
    return fig
