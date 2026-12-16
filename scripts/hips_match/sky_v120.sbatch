#!/bin/bash
#SBATCH --job-name=sky-v120
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/sky_%x_%A_%a.out
# usage: MDIR=<mosaic root> OUT=<dir> CENTER=ra,dec FILTERS="F062_n36 F146_n18 ..." sbatch --array=0-(N-1) sky_v120.sbatch
cd /home/mrizzo/roman-mast-tools
F=($FILTERS); f=${F[$SLURM_ARRAY_TASK_ID]}
python scripts/hips_match/smooth_sky.py $MDIR/filter_$f/filter_${f}_bin1.fits $OUT/sky_${f%_*}_deg2.json --deg 2 --center $CENTER
