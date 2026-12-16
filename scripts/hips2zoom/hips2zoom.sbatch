#!/bin/bash
#SBATCH --job-name=hips2zoom
#SBATCH --partition=cpu-lg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=08:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips2zoom/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/hips2zoom/hips_to_zoom.py "$@" --workers 14
