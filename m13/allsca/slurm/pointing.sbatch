#!/bin/bash
#SBATCH --job-name=m13-pnt
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=28G
#SBATCH --time=02:00:00
#SBATCH --array=0-71
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/slurm/pnt-%x-%A_%a.out
# One (SCA, pointing): stream 10 exposures, phot + DIA. sbatch --export=ALL,M13_SCA=N [--array=...]
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools   # mast_api_token.txt
export OMP_NUM_THREADS=4
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/pointing.py
