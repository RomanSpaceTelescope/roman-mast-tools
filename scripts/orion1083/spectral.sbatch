#!/bin/bash
#SBATCH --job-name=orion-spec
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/orion1083/spectral_match.py notes/figures/orion1083 3
