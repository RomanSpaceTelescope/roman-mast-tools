#!/bin/bash
#SBATCH --job-name=smoothsky
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --array=0-2
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/smooth_sky_%A_%a.out
cd /home/mrizzo/roman-mast-tools
F=(F062_n36 F146_n18 F158_n18 F213_n18)
f=${F[$SLURM_ARRAY_TASK_ID]}
M=s3-nexus/scratch2/mosaics/sky-anchor-plane/filter_$f/filter_${f}_bin1.fits
for d in 2 3; do python scripts/hips_match/smooth_sky.py $M notes/figures/hips_match/sky_${f%_*}_deg$d.json --deg $d; done
