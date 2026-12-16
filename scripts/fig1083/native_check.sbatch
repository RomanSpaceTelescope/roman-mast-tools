#!/bin/bash
#SBATCH --job-name=snap1083-check
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/fig1083/native_rgb.py check
