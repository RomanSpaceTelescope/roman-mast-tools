#!/bin/bash
#SBATCH --job-name=m13-master
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=28G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/slurm/master-%A_%a.out
# Master list of SCA = array index from its observation-4 stack.
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=4 M13_SCA=$SLURM_ARRAY_TASK_ID M13_PNG=1
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/master.py
