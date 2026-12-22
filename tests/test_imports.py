import importlib
import pkgutil

import pytest

import cellseg_benchmark
from cellseg_benchmark import _constants, metrics


@pytest.mark.parametrize(
    "module", [m.name for m in pkgutil.walk_packages(cellseg_benchmark.__path__, "cellseg_benchmark.")]
)
def test_import(module):
    importlib.import_module(module)


def test_metrics_exports():
    assert all(hasattr(metrics, name) for name in metrics.__all__)


def test_constants():
    labels = set(_constants.method_names.values())
    assert set(_constants.main_methods) <= labels
    assert set(_constants.true_cluster.values()) - {None} <= set(_constants.cell_type_colors)
    assert set(_constants.ficture_factor_to_celltype.values()) <= set(_constants.true_cluster)
