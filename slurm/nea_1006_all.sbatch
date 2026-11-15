#!/bin/bash
# NEA for every program-1006 exposure (all visits, all filters) that has no local nea.csv.
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/nea_1006_all.sbatch
#SBATCH --job-name=nea-1006-all
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
cd /home/mrizzo/roman-mast-tools
$PY notebooks/epsf_gif/fetch_nea_missing.py --program 1006 \
    --local s3-nexus/01006/exposures --out notes/nea_1006 --workers 4
