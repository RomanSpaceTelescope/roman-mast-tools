#!/bin/bash
#SBATCH --job-name=calver-all
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=02:00:00
#SBATCH --array=0-1
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/calver_%A_%a.out
cd /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120
P=(1060 1061); p=${P[$SLURM_ARRAY_TASK_ID]}
roman-metadata --program $p --no-dark --scas 1,10 --no-list --quiet --workers 8 --output meta_${p}_sca1-10.csv
