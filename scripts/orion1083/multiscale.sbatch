#!/bin/bash
#SBATCH --job-name=orion-ms
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=04:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/orion1083/multiscale.py notes/figures/orion1083/fitsat_r.json notes/figures/orion1083
