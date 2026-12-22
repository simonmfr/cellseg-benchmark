import anndata as ad
import numpy as np
import pandas as pd
import pytest

markers = {
    "ECs": ["Cldn5", "Flt1", "Pecam1"],
    "Microglia": ["Cx3cr1", "P2ry12", "Tmem119"],
    "Astrocytes": ["Aqp4", "Gja1", "Aldh1l1"],
}


@pytest.fixture
def adata():
    """60 cells, 20 per cell type, alternating between two samples; each cell expresses only its own markers."""
    types = np.repeat(list(markers), 20)
    genes = sum(markers.values(), [])
    x = np.array([[3.0 * (g in markers[t]) for g in genes] for t in types])
    obs = pd.DataFrame(
        {"cell_type_revised": pd.Categorical(types), "sample": np.tile(["s1", "s2"], 30)},
        index=[f"c{i}" for i in range(60)],
    )
    adata = ad.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))
    adata.layers["counts"] = x.copy()
    adata.layers["volume_log1p_norm"] = x.copy()
    return adata


@pytest.fixture
def marker_csv(tmp_path):
    """Marker table in the layout of positive_markers_all.csv: one column of genes per cell type."""
    path = tmp_path / "positive_markers_all.csv"
    pd.DataFrame(markers).to_csv(path)
    return path
