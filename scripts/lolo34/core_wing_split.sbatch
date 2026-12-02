#!/bin/bash
#SBATCH --job-name=lolo-corewing
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=04:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo-corewing-%A_%a.out
# usage: sbatch --array=0-N scripts/lolo34/core_wing_split.sbatch <roman-lolo run args, incl. --slurm-array>
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/core_wing_split.py "$@"
