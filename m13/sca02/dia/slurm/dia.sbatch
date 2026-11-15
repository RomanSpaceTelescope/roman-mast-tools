#!/bin/bash
#SBATCH --job-name=m13-dia
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --array=0-71
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/slurm/dia-%A_%a.out
# DIA photometry, one task per pointing. Set M13_TILES / M13_DIA / M13_GRAD with sbatch --export=ALL,...
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=4
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia.py
