#!/bin/bash
#SBATCH --job-name=lf1008res
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1008_resid/slurm-%j.out
source ~/env.sh; conda activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python scripts/lflat1008/resid_compute.py /mnt/roman-science-east-2/mrizzo/01008/l4 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1008_resid F062,F087,F106,F129,F146,F158,F184,F213
