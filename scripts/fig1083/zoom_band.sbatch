#!/bin/bash
#SBATCH --job-name=zoom1083-band
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=06:00:00
#SBATCH --array=0-15
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%A_%a.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/fig1083/native_rgb.py fullband --ntasks 16 --bin 4 --unsharp 22 1.0
