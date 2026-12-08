#!/usr/bin/env python
import pathlib
import sys

BASE_PATH = (pathlib.Path(__file__).parents[2] / "data").resolve()
SBATCH_DIR = BASE_PATH / "misc/sbatches/sbatch_dea_edgeR"
extra = " ".join(sys.argv[1:])
tag = "".join("_" + a.lstrip("-") for a in sys.argv[1:])

methods = [
    "Baysor_2D_Cellpose_1_DAPI_PolyT_0.2",
    "Baysor_2D_Cellpose_1_DAPI_PolyT_0.8",
    "Baysor_2D_Cellpose_1_DAPI_Transcripts_0.2",
    "Baysor_2D_Cellpose_1_DAPI_Transcripts_0.8",
    "Baysor_2D_Cellpose_1_nuclei_model_1.0",
    "Baysor_2D_Cellpose_2_DAPI_PolyT_0.2",
    "Baysor_2D_Cellpose_2_DAPI_PolyT_0.8",
    "Baysor_2D_Cellpose_2_DAPI_Transcripts_0.2",
    "Baysor_2D_Cellpose_2_DAPI_Transcripts_0.8",
    "Baysor_2D_denovo",
    "Baysor_3D_denovo",
    "Cellpose_1_DAPI_PolyT",
    "Cellpose_1_DAPI_Transcripts",
    "Cellpose_1_nuclei_model",
    "Cellpose_1_Merlin",
    "Cellpose_2_DAPI_PolyT",
    "Cellpose_2_DAPI_Transcripts",
    "CellposeSAM_DAPI",
    "CellposeSAM_DAPI_PolyT",
    "CellSAM_DAPI",
    "CellSAM_DAPI_PolyT",
    "ComSeg_Cellpose_1_nuclei_model",
    "Ficture_segments",
    "Ficture_segments_dapi",
    "Negative_Control_Rastered_5",
    "Negative_Control_Rastered_10",
    "Negative_Control_Rastered_25",
    "Negative_Control_Visium",
    "Negative_Control_Voronoi",
    "Proseg_3D_Cellpose_1_DAPI_Transcripts",
    "Proseg_3D_Cellpose_1_DAPI_PolyT",
    "Proseg_3D_Cellpose_1_nuclei_model",
    "Proseg_3D_Cellpose_2_DAPI_PolyT",
    "Proseg_3D_Cellpose_2_DAPI_Transcripts",
    "Proseg_3D_vpt3D_DAPI_nuclei",
    "Proseg_3D_vpt3D_DAPI_PolyT",
    "Proseg_3D_vpt3D_DAPI_PolyT_nuclei",
    "SIS_DAPI_total_mrna",
    "vpt_2D_DAPI_PolyT",
    "vpt_2D_DAPI_nuclei",
    "vpt_2D_DAPI_PolyT_nuclei",
    "vpt_3D_DAPI_PolyT",
    "vpt_3D_DAPI_nuclei",
    "vpt_3D_DAPI_PolyT_nuclei",
    "Watershed_Merlin",
]

SBATCH_DIR.mkdir(parents=False, exist_ok=True)

for seg_method in methods:
    if seg_method == "Negative_Control_Rastered_5":
        time_limit, memory = "1-00:00:00", "200G"
    elif any(k in seg_method for k in ["Baysor", "Cellpose"]) or seg_method in [
        "Negative_Control_Rastered_10",
        "Negative_Control_Voronoi",
    ]:
        time_limit, memory = "10:00:00", "150G"
    else:
        time_limit, memory = "02:00:00", "25G"

    job_name = f"dea_edgeR_aging_{seg_method}{tag}"
    sbatch_file = SBATCH_DIR / f"{job_name}.sbatch"

    with open(sbatch_file, "w") as f:
        f.write(f"""#!/bin/bash
#SBATCH -p lrz-cpu
#SBATCH --qos=cpu
#SBATCH -t {time_limit}
#SBATCH --mem={memory}
#SBATCH -J {job_name}
#SBATCH -o {BASE_PATH}/misc/logs/merged/%x.log
#SBATCH --container-image="{BASE_PATH}/misc/enroot_images/testing/analysis.sqsh"

set -eu
cd /dss/dsshome1/0C/ra98gaq/git/cellseg-benchmark-main
mamba activate analysis

python scripts/analysis/dea_edgeR.py aging {seg_method} {extra}
""")
