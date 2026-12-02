#!/bin/bash
#SBATCH --job-name=lolo34-cutouts
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo34-cutouts-%A_%a.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/star_cutouts_crnl.py ${LOLO_RUN:-s3-nexus/01024/lolo34_pedref_no60} ${SLURM_ARRAY_TASK_ID} notes/figures/lolo34_summary/cutouts
