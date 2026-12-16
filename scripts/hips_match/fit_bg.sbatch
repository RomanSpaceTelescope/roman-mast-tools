#!/bin/bash
#SBATCH --job-name=hipsfit
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/fit_%j_%a.out
#SBATCH --array=0-1
cd /home/mrizzo/roman-mast-tools
OPTS=("--bg" "--sat --bg")
TAGS=("bg" "satbg")
python scripts/hips_match/fit2.py notes/figures/hips_match/scatter_o9.npz notes/figures/hips_match/fit4${TAGS[$SLURM_ARRAY_TASK_ID]}.json ${OPTS[$SLURM_ARRAY_TASK_ID]}
