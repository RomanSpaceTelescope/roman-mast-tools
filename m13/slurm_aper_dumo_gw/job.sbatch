#!/bin/bash
#SBATCH --job-name=m13-apergw
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-23
#SBATCH --output=/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/slurm_aper_dumo_gw/slurm-%A_%a.out
set -euo pipefail
source ~/env.sh
export M13_NTASK=24 M13_THREADS=4 M13_DUMO=1 M13_OUTDIR=aper_dumo_gw
cd /tmp
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/aper.py
