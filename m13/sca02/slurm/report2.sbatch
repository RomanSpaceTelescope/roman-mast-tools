#!/bin/bash
#SBATCH --job-name=m13-report2
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=08:00:00

#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/report2-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=4
export M13_LCDIR=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/phot/lc_r2.5_decontam; /home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/search.py report
