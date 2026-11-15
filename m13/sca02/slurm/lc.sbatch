#!/bin/bash
#SBATCH --job-name=m13-lc
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --time=06:00:00

#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/lc-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=8
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/lc.py
