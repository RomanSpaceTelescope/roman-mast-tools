#!/bin/bash
#SBATCH --job-name=cov1084
#SBATCH --time=01:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --array=0-4
#SBATCH --output=scripts/cov1084/nexp-%A_%a.out
cd /home/mrizzo/roman-mast-tools
F=(F087_n12 F106_n12 F129_n36 F158_n185 F184_n84)
python scripts/cov1084/nexp_bin_all.py ${F[$SLURM_ARRAY_TASK_ID]}
