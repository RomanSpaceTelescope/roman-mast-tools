#!/bin/bash
#SBATCH --job-name=hipshdr
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/fit_hdr_%j.out
cd /home/mrizzo/roman-mast-tools
python scripts/hips_match/fit_hdr.py notes/figures/hips_match/fit_hdr.json
