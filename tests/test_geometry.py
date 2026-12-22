import anndata as ad
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import spatialdata as sd
from shapely.geometry import box

from cellseg_benchmark import sdata_utils as su

micron_to_pixel = np.array([[10.0, 0, 5], [0, 10, 5], [0, 0, 1]])


def test_2d_metrics():
    square = su._compute_2d_metrics(box(0, 0, 10, 10), 10.5)
    assert square["volume_final"] == 1050
    assert square["circularity"] == pytest.approx(np.pi / 4)
    assert square["elongation"] == pytest.approx(0)
    assert su._compute_2d_metrics(box(0, 0, 20, 5), 1)["elongation"] == pytest.approx(0.75)


def test_3d_volume():
    stack = gpd.GeoDataFrame({"ZIndex": [3, 1, 0, 2], "geometry": [box(0, 0, 10, 10)] * 4})
    m = su._compute_3d_metrics(stack, 1.5, global_z_min=0, global_z_max=6)
    assert m["volume_sum"] == 600
    assert m["volume_final"] == 450 + 75
    assert m["num_z_planes"] == 4


def test_calculate_volume_keeps_baysor_elongation():
    method = "Baysor_2D_denovo"
    shapes = gpd.GeoDataFrame(geometry=[box(0, 0, 20, 5), box(0, 0, 10, 10)], index=["a", "b"])
    obs = pd.DataFrame({"elongation": [9.0, 9.0]}, index=["a", "b"])
    sdata = sd.SpatialData(
        shapes={
            f"boundaries_{method}": sd.models.ShapesModel.parse(
                shapes, transformations={"micron": sd.transformations.Identity()}
            )
        },
        tables={f"adata_{method}": ad.AnnData(obs=obs)},
    )
    obs = su.calculate_volume(method, sdata, n_planes_2d=7)[f"adata_{method}"].obs
    assert obs.elongation_baysor.tolist() == [9, 9]
    assert obs.elongation.tolist() == pytest.approx([0.75, 0])
    assert obs.volume_final.tolist() == pytest.approx([1050, 1050])


# image-based methods store pixels, all others microns; Merlin's Cellpose is the exception
@pytest.mark.parametrize(
    "method, in_pixels",
    [
        ("Cellpose_1_DAPI_PolyT", True),
        ("vpt_2D_DAPI_PolyT", False),
        ("Baysor_2D_denovo", False),
        ("Cellpose_1_Merlin", False),
    ],
)
def test_transformations(method, in_pixels, tmp_path):
    shapes = sd.models.ShapesModel.parse(gpd.GeoDataFrame(geometry=[box(15, 15, 25, 25)]))
    su.assign_transformations(shapes, method, sd.transformations.Affine(micron_to_pixel, ("x", "y"), ("x", "y")))
    micron, pixel = ([1, 1, 2, 2], [15, 15, 25, 25]) if in_pixels else ([15, 15, 25, 25], [155, 155, 255, 255])
    assert sd.transform(shapes, to_coordinate_system="micron").total_bounds.tolist() == pytest.approx(micron)
    assert sd.transform(shapes, to_coordinate_system="pixel").total_bounds.tolist() == pytest.approx(pixel)

    (tmp_path / "images").mkdir()
    np.savetxt(tmp_path / "images" / "micron_to_mosaic_pixel_transform.csv", micron_to_pixel)
    adata = ad.AnnData(obs=pd.DataFrame({"cell": ["a"]}, index=["a"]), obsm={"spatial": np.array([[15.0, 15.0]])})
    adata.uns["spatialdata_attrs"] = {"region": "x", "region_key": "x", "instance_key": "cell"}
    su.transform_adata({f"adata_{method}": adata}, method, data_path=tmp_path)
    assert adata.obsm["spatial_microns"].tolist() == [micron[:2]]
    assert adata.obsm["spatial_pixel"].tolist() == [pixel[:2]]
    assert adata.obs.cell_id.tolist() == ["a"]
