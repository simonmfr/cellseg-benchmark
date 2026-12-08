#!/usr/bin/env python
import argparse
import pathlib
import yaml

parser = argparse.ArgumentParser(description="Generate sbatch scripts for FICTURE.")
parser.add_argument(
    "cohort", help="Cohort name (filters samples by metadata key prefix)."
)
parser.add_argument("--per_z", action="store_true", help="One run per z plane (0-6), plus every 7th transcript as control (sub).")
args = parser.parse_args()
BASE_PATH = (pathlib.Path(__file__).parents[2] / "data").resolve()
runtime = "08:00:00" if args.cohort in ("VizgenMouseBrain", "ABCAtlas") else "04:00:00"
SBATCH_DIR = BASE_PATH / "misc/sbatches/sbatch_Ficture"
SBATCH_DIR.mkdir(parents=True, exist_ok=True)

with open(f"{BASE_PATH}/misc/sample_metadata.yaml") as f:
    samples = yaml.safe_load(f)

count = 0
for key, value in samples.items():
    if not key.startswith(args.cohort):
        continue
    for z in [*range(7), "sub"] if args.per_z else [""]:
        name = f"{key}_z{z}" if args.per_z else key
        count += 1
        (SBATCH_DIR / f"{name}.sbatch").write_text(f"""#!/bin/bash
#SBATCH --clusters=cm4
#SBATCH --partition=cm4_tiny
#SBATCH --qos=cm4_tiny
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH -t {runtime}
#SBATCH -J Ficture_{name}
#SBATCH -o {BASE_PATH}/misc/logs/outputs/Ficture_{name}.out
#SBATCH -e {BASE_PATH}/misc/logs/errors/Ficture_{name}.err
#SBATCH --get-user-env
source $HOME/.bashrc
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate ficture
bash {pathlib.Path(__file__).resolve().parents[1]}/ficture/ficture.sh {key} {value["path"]}/detected_transcripts.csv {z}
""")

print(f"Wrote {count} sbatch scripts to {SBATCH_DIR}")