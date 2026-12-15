#!/usr/bin/env python
"""edgeR pseudobulk DEA of Jin et al. 2025 scRNA-seq (aged vs adult), matched to the MERFISH aging DEA: sampled regions, same cell types, panel genes (or all with --all_genes)."""

import argparse
import importlib.resources
import pathlib
import sys

import anndata2ri
import numpy as np
import pandas as pd
import rpy2.robjects as ro
import scanpy as sc
from rpy2.robjects.conversion import localconverter

sys.path.insert(0, str(pathlib.Path(__file__).parents[2]))
import cellseg_benchmark as csb
from cellseg_benchmark._constants import BASE_PATH
from cellseg_benchmark.dea_utils import prepare_adata_for_rpy2, pseudobulk, safe_sheet

p = argparse.ArgumentParser()
p.add_argument("--all_genes", action="store_true")
args = p.parse_args()

jin_dir = pathlib.Path(BASE_PATH) / "misc" / "Jin_count_data"
panel_xlsx = (
    pathlib.Path(BASE_PATH)
    / "analysis/aging/Proseg_3D_vpt3D_DAPI_PolyT_nuclei/dea/aging-by-celltype_pseudobulk_edgeR_LRT_WT_24vsWT_3.xlsx"
)
subclasses = {
    "Endo_NN": "ECs",
    "Peri_NN": "Pericytes",
    "SMC_NN": "SMCs",
    "VLMC_NN": "VLMCs",
    "BAM_NN": "BAMs",
    "Microglia_NN": "Microglia",
    "Astro-TE_NN": "Astrocytes",
    "Oligo_NN": "Oligodendrocytes",
    "OPC_NN": "OPCs",
}

ro.r["source"](str(importlib.resources.files(csb) / "dea_utils.r"))
genes = pd.concat(pd.read_excel(panel_xlsx, sheet_name=None).values()).gene.unique()

adata = sc.read_h5ad(jin_dir / "adata_cleaned_int32.h5ad", backed="r")
obs = adata.obs
subclass = obs.subclass_label.astype(str).str.replace(" ", "_")
cell_type = subclass.map(subclasses)
cell_type[subclass.str.endswith("Glut")] = "Neurons-Glut"
cell_type[subclass.str.endswith("Gaba")] = "Neurons-Gaba"
keep = (obs.broad_roi.isin(["Isocortex", "CNU", "HY", "Hy"]) | obs.roi.isin(["HIP", "HIP - CA"])) & cell_type.notna()
adata = adata[keep.to_numpy(), args.all_genes | adata.var_names.isin(genes)].to_memory()
print(f"{adata.n_obs} cells, {adata.n_vars} genes, {adata.var_names.isin(genes).sum()} of {len(genes)} panel genes")

adata.obs["cell_type"] = cell_type[keep].str.replace("-", "_").to_numpy()
adata.layers["counts"] = adata.X
adata.obs["volume_final"] = np.asarray(adata.X.sum(axis=1)).ravel()
pb = pseudobulk(adata, ["cell_type", "external_donor_name"], ["age_cat"])
pb = prepare_adata_for_rpy2(pb)
print(pb.obs.groupby(["cell_type", "age_cat"], observed=True).size().unstack())

results = []
for t in pb.obs.cell_type.unique():
    a = pb[pb.obs.cell_type == t].copy()
    if a.obs.age_cat.value_counts().reindex(["adult", "aged"], fill_value=0).min() < 2:
        print(f"Skip {t}: < 2 donors per age")
        continue
    with localconverter(ro.default_converter + ro.pandas2ri.converter + anndata2ri.converter):
        res = ro.r["edgeR_loop"](
            adata=a,
            group_i=t,
            edger_methods=["LRT"],
            test_groups=["aged"],
            ref_group="adult",
            condition_col="age_cat",
            batch_col=ro.NULL,
        )
    results.append(pd.DataFrame(res).assign(subset=t))

df = pd.concat(results, ignore_index=True)
used = set()
with pd.ExcelWriter(
    jin_dir / f"jin-by-celltype_pseudobulk_edgeR_LRT_agedvsadult{'_all_genes' if args.all_genes else ''}.xlsx"
) as writer:
    for t, d in df.groupby("subset"):
        d[["subset", "gene", "FC", "logFC", "PValue", "FDR"]].sort_values("PValue").to_excel(
            writer, sheet_name=safe_sheet(t, used), index=False
        )
