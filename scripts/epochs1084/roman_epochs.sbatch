#!/bin/bash
#SBATCH --job-name=epochs1084
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:30:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/epochs1084_%j.out
cd /home/mrizzo/roman-mast-tools; source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
python -u scripts/epochs1084/roman_epochs.py query
