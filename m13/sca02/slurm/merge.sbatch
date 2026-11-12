#!/bin/bash
#SBATCH --job-name=m13-merge
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00

#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/merge-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=4
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/merge.py
