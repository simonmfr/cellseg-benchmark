import numpy as np
import pandas as pd
import pytest

from cellseg_benchmark.cell_annotation_utils import annotate_clusters, group_cell_types, scalpel_qc


def test_group_cell_types():
    subclasses = pd.Series(
        [
            "331 Peri NN",
            "334 Microglia NN",
            "007 L2/3 IT CTX Glut",
            "037 DG Glut",
            "052 Pvalb Gaba",
            "045 OB-STR-CTX Inh IMN",
            "338 Lymphoid NN",
            "Unknown",
        ]
    )
    assert group_cell_types(subclasses).tolist() == [
        "Pericytes",
        "Microglia",
        "Neurons-Glut",
        "Neurons-Glut",
        "Neurons-Gaba",
        "Neurons-Gaba",
        None,
        "Unknown",
    ]
    with pytest.raises(AssertionError, match="CELL_TYPE_GROUPS"):
        group_cell_types(pd.Series(["999 Unseen NN"]))


def test_scalpel_qc():
    rng = np.random.default_rng(0)
    groups = {
        "unimodal": np.r_[rng.normal(0.8, 0.02, 100), 0.3, 0.5, -0.1],
        "bimodal": np.r_[rng.normal(0.8, 0.02, 100), rng.normal(0.5, 0.02, 60)],
        "single_high": [0.5],
        "single_low": [0.1],
    }
    cor = pd.concat({name: pd.Series(values) for name, values in groups.items()})
    qc = scalpel_qc(cor, pd.Series(cor.index.get_level_values(0), index=cor.index))

    assert qc.qc_passed["unimodal"][:100].mean() > 0.9
    assert not qc.qc_passed["unimodal"][100:].any()
    assert qc.is_bimodal_supertype["bimodal"].all()
    assert qc.qc_passed["bimodal"][:100].mean() > 0.9
    assert not qc.qc_passed["bimodal"][100:].any()
    assert qc.qc_passed[["single_high", "single_low"]].tolist() == [True, False]


def test_annotate_clusters(adata, marker_csv):
    adata.obs["mmc"] = adata.obs.cell_type_revised.astype(str).replace("Astrocytes", "Undefined")
    adata.obs.loc[["c0", "c1", "c2"], "mmc"] = "Microglia"
    vote, revised = annotate_clusters(adata, "cell_type_revised", "mmc", marker_csv)

    assert vote.groupby(adata.obs.cell_type_revised, observed=True).first().to_dict() == {
        "Astrocytes": "Undefined",
        "ECs": "ECs",
        "Microglia": "Microglia",
    }
    assert (revised == adata.obs.cell_type_revised.astype(str)).all()
