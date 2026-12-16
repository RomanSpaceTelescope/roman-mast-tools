#!/bin/bash
#SBATCH --job-name=zoom1083-export
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=10:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/fig1083/zoom_native.py --formats html --workers 14
