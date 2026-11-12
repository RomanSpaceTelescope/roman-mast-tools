#!/bin/bash
#SBATCH --job-name=m13-forced
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-35
#SBATCH --output=slurm-%A_%a.out
set -euo pipefail
source ~/env.sh
export M13_ALL=1 M13_NTASK=36 M13_WORK4=/home/mrizzo/m13_work/step4_all
cd /home/mrizzo/m13_work
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python step4.py
