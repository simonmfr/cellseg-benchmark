import logging
import re
from pathlib import Path
from typing import Any, Optional

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


def pseudobulk(adata, by, obs_keys=(), min_cells=15):
    """Sum counts per `by` group; keep groups with >= min_cells cells. Adds n_cells_sum, volume_mean, volume_sum."""
    pb = sc.get.aggregate(adata, by=by, func="sum", layer="counts")
    pb.X = pb.layers.pop("sum").astype(np.int64)
    g = adata.obs.groupby(by, observed=True)
    meta = g["volume_final"].agg(
        n_cells_sum="size", volume_mean="mean", volume_sum="sum"
    )
    pb.obs = pb.obs.join(meta.join(g[list(obs_keys)].first()), on=by)
    return pb[pb.obs["n_cells_sum"] >= min_cells].copy()


def prepare_adata_for_rpy2(adata_, key="cell_type"):
    """Make AnnData rpy2 compatible."""
    if isinstance(adata_.X, np.ndarray):
        adata_.X = sp.csr_matrix(adata_.X.astype(np.float32))
    else:
        adata_.X = sp.csr_matrix(adata_.X)

    for key_name in [
        "condition_colors",
        key + "_colors",
        key + "_sample_colors",
        "sample_colors",
        "batch_colors",
        "pca",
    ]:
        if key_name in adata_.uns and isinstance(adata_.uns[key_name], np.ndarray):
            adata_.uns[key_name] = adata_.uns[key_name].tolist()

    for key_name, value in adata_.obsm.items():
        if isinstance(value, np.ndarray):
            adata_.obsm[key_name] = pd.DataFrame(value, index=adata_.obs.index)

    if "X_pca" in adata_.obsm:
        adata_.obsm["X_pca"] = sp.csc_matrix(adata_.obsm["X_pca"])

    for key_name, value in adata_.varm.items():
        if isinstance(value, np.ndarray):
            adata_.varm[key_name] = pd.DataFrame(value, index=adata_.var.index)

    for col in adata_.obs.filter(like="volume").columns:
        adata_.obs[col] = adata_.obs[col].astype(float)

    if hasattr(adata_, "layers"):
        del adata_.layers

    for col in adata_.var.columns:
        if pd.api.types.is_unsigned_integer_dtype(adata_.var[col].dtype):
            adata_.var[col] = adata_.var[col].astype("int64")

    for col in adata_.obs.columns:
        if pd.api.types.is_unsigned_integer_dtype(adata_.obs[col].dtype):
            adata_.obs[col] = adata_.obs[col].astype("int64")

    return adata_


def add_ensembl_id(
    df: pd.DataFrame,
    species: str = "mouse",
    mg: Optional[Any] = None,
    logger: Optional[logging.Logger] = None,
    *,
    out_col: str = "ensembl_id",
    max_renames_preview: int = 20,
) -> pd.DataFrame:
    """Map gene symbols to Ensembl IDs, works if genes are in index or 'gene' column."""
    import mygene

    mg = mg or mygene.MyGeneInfo()

    # detect source
    source_is_index = "gene" not in df.columns
    genes = (df.index if source_is_index else df["gene"]).astype(str)

    sym_to_ens, alias_renames = {}, {}
    direct_q, alias_q = set(), set()

    for scope in ("symbol", "alias"):
        need = [
            g for g in genes.unique() if g not in sym_to_ens and g not in alias_renames
        ]
        if not need:
            break
        for h in mg.querymany(
            need, scopes=scope, species=species, fields="ensembl.gene,symbol"
        ):
            ens = _first_ens(h.get("ensembl"), species)
            canon, q = h.get("symbol") or h.get("query"), h.get("query")
            if not (ens and canon):
                continue
            sym_to_ens.setdefault(canon, ens)
            if scope == "symbol" and q:
                direct_q.add(q)
            elif scope == "alias" and q and q != canon:
                alias_renames[q] = canon
                alias_q.add(q)

    # apply alias renames
    if alias_renames:
        if source_is_index:
            df.rename(index=alias_renames, inplace=True)
        else:
            df["gene"] = df["gene"].replace(alias_renames)
        genes = (df.index if source_is_index else df["gene"]).astype(str)

    df[out_col] = genes.map(sym_to_ens).fillna("NA")

    if logger:
        n_input, normalized = (
            len(genes.unique()),
            {alias_renames.get(s, s) for s in genes.unique()},
        )
        mapped = sum(s in sym_to_ens for s in normalized)
        logger.info(
            f"{n_input} unique symbols -> {mapped} mapped ({mapped / n_input * 100:.1f}%)"
        )
        if alias_renames and max_renames_preview:
            items = list(alias_renames.items())
            preview = ", ".join(f"{a}->{s}" for a, s in items[:max_renames_preview])
            more = len(items) - min(len(items), max_renames_preview)
            logger.info(
                f"Renamed aliases: {preview}{' (+' + str(more) + ' more)' if more else ''}"
            )

    return df


def _first_ens(x, species="mouse"):
    """First Ensembl gene ID of the species from a dict or list of dicts (mygene also returns other species' IDs)."""
    prefix = {"mouse": "ENSMUSG", "human": "ENSG0"}[species]
    ids = [i.get("gene") for i in (x if isinstance(x, list) else [x or {}])]
    return next((i for i in ids if i and i.startswith(prefix)), None)


def add_group_sample_counts(
    df, adatas_pb, *, condition_key, sample_key, ref, test_groups, subset_group="subset"
):
    """Add per-group sample counts to a DEA results DataFrame."""
    sg = subset_group
    counts = pd.concat(
        [
            (
                a.obs.groupby(condition_key, observed=True)[sample_key]
                .nunique()
                .rename("n_samples")
                .reset_index()
                .assign(**{sg: g})
            )
            for g, a in adatas_pb.items()
        ],
        ignore_index=True,
    )

    wide = (
        counts.pivot(index=sg, columns=condition_key, values="n_samples")
        .fillna(0)
        .astype(int)
    )

    out = df.merge(
        counts[counts[condition_key].isin(test_groups)].rename(
            columns={condition_key: "test_group", "n_samples": "test_group_n"}
        )[[sg, "test_group", "test_group_n"]],
        on=[sg, "test_group"],
        how="left",
    ).merge(
        wide[[ref]].rename(columns={ref: "ref_n"}),
        left_on=sg,
        right_index=True,
        how="left",
    )

    out[["test_group_n", "ref_n"]] = (
        out[["test_group_n", "ref_n"]].fillna(0).astype(int)
    )
    # out = out.set_index("gene")
    # out.index.name = None
    return out


def safe_sheet(s, used):
    """Helper to return unique, Excel-safe sheet name."""
    s = re.sub(r"[][:*?/\\]+", "_", str(s))[:31] or "Sheet"
    base, i = s, 2
    while s in used:
        s = (base[:28] + f"_{i}")[:31]
        i += 1
    used.add(s)
    return s


def subset_by_brain_region(
    adata: ad.AnnData, method_path: Path, subset: str | None, logger: logging.Logger
):
    """Subset AnnData by brain region.

    Subset may be alias (cortex/hippocampus/white_matter/grey_matter)
    or comma-separated raw labels from brain_regions.csv.
    """
    if not subset:
        return adata, None

    REGION_MAP = {
        "grey_matter": [
            "CTX_1",
            "CTX_2",
            "HIP",
            "CAsp",
            "DG-sg",
            "STR_PAL",
            "BS",
            "MEN",
        ],
        "white_matter": ["FT"],
        "cortex": ["CTX_1", "CTX_2"],
        "hippocampus": ["HIP", "DG-sg", "CAsp"],
    }

    reg_csv = method_path / "brain_regions.csv"
    try:
        region_df = pd.read_csv(reg_csv, index_col=0)
        region_df.index = region_df.index.astype(str)
    except FileNotFoundError:
        logger.warning(f"--brain_region_subset ignored (missing {reg_csv}).")
        return adata, None
    if "brain_region" not in region_df.columns:
        logger.warning("--brain_region_subset ignored (no 'brain_region' column).")
        return adata, None

    adata.obs["brain_region"] = (
        region_df["brain_region"].reindex(adata.obs_names).astype("string")
    )

    key = subset.strip()
    requested = REGION_MAP.get(
        key.lower(), [s.strip() for s in key.split(",") if s.strip()]
    )

    valid = pd.Index(adata.obs["brain_region"].dropna().unique())
    keep = pd.Index(requested).intersection(valid).tolist()
    if not keep:
        logger.warning(
            f"--brain_region_subset ignored (none found in data): {requested}"
        )
        return adata, None
    missing = sorted(set(requested) - set(keep))
    if missing:
        logger.info(f"--brain_region_subset: ignoring absent labels: {missing}")

    before = adata.n_obs
    adata = adata[adata.obs["brain_region"].isin(keep)].copy()
    logger.info(
        f"Subsetting brain regions to {keep} (kept {adata.n_obs} of {before} cells)."
    )
    return adata, keep
