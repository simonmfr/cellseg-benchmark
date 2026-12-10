#!/usr/bin/env python
import argparse
import os
import pathlib
import subprocess

import pandas as pd
import sopa
from spatialdata import read_zarr

BASE_PATH = (pathlib.Path(__file__).parents[2] / "data").resolve()

parser = argparse.ArgumentParser(description="Compute Cellpose 2 segmentation.")
parser.add_argument("data_path", help="Path to merfish output folder.")
parser.add_argument("save_path", help="Path to output folder.")
parser.add_argument("staining", help="Staining to use for segmentation.")
args = parser.parse_args()


def main(data_path, save_path, staining):
    """Cellpose2 algorithm by sopa with dask backend parallelized."""
    sdata = sopa.io.merscope(data_path)
    translation = pd.read_csv(
        pathlib.Path(data_path, "images", "micron_to_mosaic_pixel_transform.csv"),
        sep=" ",
        header=None,
    )

    sdata.write(pathlib.Path(save_path, "sdata_tmp.zarr"), overwrite=True)
    sdata = read_zarr(pathlib.Path(save_path, "sdata_tmp.zarr"))

    sopa.make_image_patches(sdata, patch_width=8900, patch_overlap=178)

    sopa.settings.parallelization_backend = "dask"
    sopa.settings.dask_client_kwargs["n_workers"] = int(
        os.getenv("SLURM_JOB_NUM_NODES", 1)
    ) * int(os.getenv("SLURM_NTASKS_PER_NODE", 1))
    sopa.settings.dask_client_kwargs["timeout"] = "600000"

    sopa.segmentation.cellpose(
        sdata,
        channels=[staining, "DAPI"],
        pretrained_model=str(pathlib.Path(
            BASE_PATH,
            "misc/cellpose_custom_models",
            f"CP_DAPI_{staining}",
        )),
        diameter=89,
        flow_threshold=2,
        cellprob_threshold=-6,
        min_area=2000,
    )

    sopa.aggregate(
        sdata, gene_column="gene", aggregate_channels=True, min_transcripts=10
    )
    sopa.io.explorer.write(
        pathlib.Path(save_path, "sdata.explorer"),
        sdata,
        gene_column="gene",
        ram_threshold_gb=4,
        pixel_size=1 / translation.iloc[0, 0],
    )

    del sdata[list(sdata.images.keys())[0]], sdata[list(sdata.points.keys())[0]]
    sdata.write(pathlib.Path(save_path, "sdata.zarr"), overwrite=True)
    subprocess.run(["rm", "-r", pathlib.Path(save_path, "sdata_tmp.zarr")])


if __name__ == "__main__":
    main(args.data_path, args.save_path, args.staining)
