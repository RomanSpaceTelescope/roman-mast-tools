#!/bin/bash
#SBATCH --job-name=lolo34-pedref
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo34-pedref-%A_%a.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/export_pedestal.py ${LOLO_RUN:-s3-nexus/01024/lolo34} ${LOLO_PEDREF:-s3-nexus/01024/lolo34/pedestal_ref} ${SLURM_ARRAY_TASK_ID}
