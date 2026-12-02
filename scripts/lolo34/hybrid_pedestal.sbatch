#!/bin/bash
#SBATCH --job-name=lolo27-hybrid
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=slurm/_runs/sbatch/lolo27-hybrid-%A_%a.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
R=s3-nexus/01024
python -W ignore scripts/lolo34/hybrid_pedestal.py $R/lolo27_ped34 $R/lolo34/pedestal_ref $R/lolo27_hybrid/pedestal_ref ${SLURM_ARRAY_TASK_ID}
