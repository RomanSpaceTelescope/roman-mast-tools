#!/bin/bash
#SBATCH --job-name=m13-aper
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-23
#SBATCH --output=/home/mrizzo/m13_aper_logs/slurm-%A_%a.out
set -euo pipefail
source ~/env.sh
export M13_NTASK=24 M13_THREADS=4
cd /tmp
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/aper.py
