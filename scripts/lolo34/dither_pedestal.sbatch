#!/bin/bash
#SBATCH --job-name=lolo34-dped
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo34-dped-%j.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/dither_pedestal.py s3-nexus/01024/lolo34 notes/figures/lolo34_summary
