#!/bin/bash
#SBATCH --job-name=calver
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=03:00:00
#SBATCH --array=0-1
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/calver/calver_%A_%a.out
cd /home/mrizzo/roman-mast-tools/notes/figures/hips_match/calver
P=(1060 1061); p=${P[$SLURM_ARRAY_TASK_ID]}
roman-metadata --program $p --filter F213 --no-list --quiet --workers 8 --output meta_${p}_F213.csv
