#!/bin/bash
#SBATCH --job-name=vega-lsf
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH --array=0-8
#SBATCH --output=_runs/vega1085/lsf_%A_%a.out
# one task per (filter, SCA): F062/F087/F146 × WFI01/09/17
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
F=(F062 F062 F062 F087 F087 F087 F146 F146 F146); S=(1 9 17 1 9 17 1 9 17)
python scripts/vega1085/stpsf_lsf.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/lsf ${F[$SLURM_ARRAY_TASK_ID]} ${S[$SLURM_ARRAY_TASK_ID]}
