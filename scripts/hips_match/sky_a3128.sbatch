#!/bin/bash
#SBATCH --job-name=sky-a3128
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=0-2
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/a3128/sky_%A_%a.out
cd /home/mrizzo/roman-mast-tools
F=(F062_n36 F106_n18 F146_n18); f=${F[$SLURM_ARRAY_TASK_ID]}
python scripts/hips_match/smooth_sky.py s3-nexus/scratch3/mosaics/sky_anchor_plane/filter_$f/filter_${f}_bin1.fits notes/figures/hips_match/a3128/sky_${f%_*}_deg2.json --deg 2 --center 52.649709,-52.591594
