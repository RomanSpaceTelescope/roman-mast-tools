#!/bin/bash
#SBATCH --job-name=m13-stack
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/allsca/slurm/stack-%A_%a.out
# Observation-4 native stack (72 exposures) of SCA = array index, streamed from MAST, on 004001_0001's grid.
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
S=$(printf %02d $SLURM_ARRAY_TASK_ID)
roman-fits --program 1055 --filter F146 --detector WFI$S --observation 4 --group-by dither \
    --stack --scas $SLURM_ARRAY_TASK_ID --out-dir $ROMAN_PHOT_OUTPUT_ROOT/01055/analysis/m13_work/sca$S/stack
