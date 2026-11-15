#!/bin/bash
# Compute NEA for program-1006 F106 exposures that have no local nea.csv (EDB queries).
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/nea_f106_missing.sbatch
#SBATCH --job-name=nea-1006-f106
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
cd /home/mrizzo/roman-mast-tools
$PY notebooks/epsf_gif/fetch_nea_missing.py --program 1006 --filter f106 \
    --local s3-nexus/01006/exposures --out notes/nea_1006 --workers 4 --visit 0100601001001003
