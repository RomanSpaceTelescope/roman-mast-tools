#!/bin/bash
#SBATCH --job-name=m13-search2
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --array=0-31
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/search2-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=2
export M13_NTASK=32 M13_LCDIR=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/phot/lc_r2.5_decontam; /home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/search.py search
