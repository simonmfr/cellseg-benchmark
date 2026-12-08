#!/usr/bin/env python
import argparse
import importlib.resources
import logging
import pathlib
import sys

import anndata as ad
import anndata2ri
import pandas as pd
import rpy2.rinterface_lib.callbacks as rcb
import rpy2.robjects as ro
import scanpy as sc
from rpy2.robjects.conversion import localconverter

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import cellseg_benchmark as csb
from cellseg_benchmark._constants import BASE_PATH, cell_type_colors
from cellseg_benchmark.adata_utils import plot_pseudobulk_pca
from cellseg_benchmark.dea_utils import (
    add_ensembl_id,
    add_group_sample_counts,
    prepare_adata_for_rpy2,
    pseudobulk,
    safe_sheet,
)

p = argparse.ArgumentParser(description="edgeR pseudobulk DEA per cell type")
p.add_argument("cohort")
p.add_argument("seg_method")
p.add_argument("--sample_key", default="sample")
p.add_argument("--subset_key", default="cell_type")
p.add_argument("--condition_key", default="condition")
p.add_argument("--ref", default="WT_3")
p.add_argument("--batch_key", default="slide")
p.add_argument("--edger_methods", nargs="+", default=["LRT"], choices=["LRT", "QL"])
p.add_argument("--min_cells", type=int, default=15)
p.add_argument(
    "--vascular_col", choices=["cell_type_vascular", "cell_type_incl_zonation"]
)
p.add_argument("--keep_contaminated", action="store_true")
args = p.parse_args()

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s [%(levelname)s]: %(message)s"
)
logger = logging.getLogger("dea")
rcb.consolewrite_print = rcb.consolewrite_warnerror = lambda x: logger.info(
    f"R: {x.strip()}"
)
ro.r["source"](str(importlib.resources.files(csb) / "dea_utils.r"))

method_path = pathlib.Path(BASE_PATH) / "analysis" / args.cohort / args.seg_method
output_dir = method_path / "dea" / (args.vascular_col or "")
if args.keep_contaminated:
    output_dir = output_dir.with_name(output_dir.name + "_with_contaminated")
output_dir.mkdir(parents=True, exist_ok=True)

logger.info("Loading integrated AnnData...")
adata = sc.read_h5ad(method_path / "adatas" / "adata_integrated.h5ad.gz")
cell_type = adata.obs["cell_type_revised"].astype(str)
if args.vascular_col:
    vascular = ad.read_h5ad(
        method_path / "adatas" / "adata_vascular_subset.h5ad.gz", backed="r"
    ).obs[args.vascular_col]
    contaminated = cell_type.isin(
        ["ECs", "SMCs", "Pericytes", "VLMCs", "BAMs"]
    ) & ~cell_type.index.isin(vascular.index)
    cell_type.update(vascular.astype(str))
    logger.info(f"Contaminated vascular cells: {contaminated.sum()}")
adata.obs["cell_type"] = cell_type
if args.vascular_col and not args.keep_contaminated:
    adata = adata[~contaminated.to_numpy()].copy()
adata.obs[args.subset_key] = (
    adata.obs[args.subset_key]
    .astype(str)
    .str.replace(r"[ /-]", "_", regex=True)
    .str.replace(r"[+()]", "", regex=True)
)
for col in [args.condition_key, args.sample_key, args.subset_key]:
    adata.obs[col] = adata.obs[col].astype("category")
test_groups = [g for g in adata.obs[args.condition_key].cat.categories if g != args.ref]
for cond, d in adata.obs.groupby(args.condition_key, observed=True):
    logger.info(f"{cond}: {', '.join(d[args.sample_key].unique())}")

obs_keys = [args.condition_key]
if args.batch_key in adata.obs:
    obs_keys.append(args.batch_key)
else:
    logger.warning(f"No '{args.batch_key}' in obs, no batch covariate.")
    args.batch_key = None

logger.info("Pseudobulking...")
adata_pb = pseudobulk(
    adata, [args.subset_key, args.sample_key], obs_keys, args.min_cells
)
adata_all = pseudobulk(adata, [args.sample_key], obs_keys, args.min_cells)
adata_all.obs[args.subset_key] = "all"
adata_pb = ad.concat([adata_pb, adata_all])
del adata

plot_pseudobulk_pca(adata_pb, args, output_dir, cell_type_colors, logger)

logger.info("Run DEA...")
adata_pb = prepare_adata_for_rpy2(adata_pb, key=args.subset_key)
adatas_pb = {
    k: adata_pb[adata_pb.obs[args.subset_key] == k].copy()
    for k in adata_pb.obs[args.subset_key].unique()
}
conv = ro.default_converter + ro.pandas2ri.converter + anndata2ri.converter
results = []
for group, a in adatas_pb.items():
    n = a.obs.groupby(args.condition_key, observed=True)[args.sample_key].nunique()
    if (n < 2).any():
        logger.warning(f"Skip {group}, too few samples: {n.to_dict()}")
        continue
    with localconverter(conv):
        res = ro.r["edgeR_loop"](
            adata=a,
            group_i=group,
            edger_methods=args.edger_methods,
            test_groups=test_groups,
            ref_group=args.ref,
            condition_col=args.condition_key,
            batch_col=args.batch_key,
        )
    if res is not ro.NULL:
        results.append(pd.DataFrame(res).assign(subset=group))

df = pd.concat(results, ignore_index=True).drop(columns="result_id")
df = add_group_sample_counts(
    df,
    adatas_pb,
    condition_key=args.condition_key,
    sample_key=args.sample_key,
    ref=args.ref,
    test_groups=test_groups,
)
front = ["subset", "gene", "FC", "logFC", "PValue", "FDR", "method", "test"]
df = df[front + [c for c in df.columns if c not in front]]
df = add_ensembl_id(df, logger=logger)

subset_name = args.subset_key.replace("_", "")
for (method, test), d in df.groupby(["method", "test"]):
    name = f"{args.cohort}-by-{subset_name}_pseudobulk_{method}_{test}.xlsx"
    used = set()
    with pd.ExcelWriter(output_dir / name) as writer:
        for group in sorted(d["subset"].unique(), key=lambda x: (x != "all", x)):
            d[d["subset"] == group].dropna(axis=1, how="all").sort_values(
                "PValue"
            ).to_excel(writer, sheet_name=safe_sheet(group, used), index=False)
    logger.info(f"Wrote {name}")
