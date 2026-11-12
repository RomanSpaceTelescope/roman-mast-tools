#!/bin/bash
#SBATCH --job-name=m13-phot
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-47
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/phot-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=2
export M13_NTASK=48; /home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/phot.py
