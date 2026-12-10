#!/bin/bash
#SBATCH --job-name=mastbox1084
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --array=0-12
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/mastbox1084_%A_%a.out
C=(HST JWST GALEX SWIFT PS1 Kepler K2 SPITZER_SHA IUE FUSE HLSP TESS Roman)
cd /home/mrizzo/roman-mast-tools; source ~/env.sh
timeout 50m python -u scripts/overlap1084/mast_box.py ${C[$SLURM_ARRAY_TASK_ID]} || echo "${C[$SLURM_ARRAY_TASK_ID]} ERROR timeout/exit $?"
