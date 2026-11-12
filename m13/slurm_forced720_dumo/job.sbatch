#!/bin/bash
#SBATCH --job-name=m13-dumo
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-35
#SBATCH --output=/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/slurm_forced720_dumo/slurm-%A_%a.out
set -euo pipefail
source ~/env.sh
export M13_ALL=1 M13_NTASK=36 M13_DUMO=1 M13_WORK4=/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/step4_dumo
cd /home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python step4.py
