#!/bin/bash
#SBATCH --job-name=lolo34-cluster
#SBATCH --partition=mem-sm
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=slurm/_runs/sbatch/lolo34-cluster-%j.out
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/cluster.py s3-nexus/01024/lolo34 notes/figures/lolo34_summary
