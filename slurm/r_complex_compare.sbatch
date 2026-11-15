#!/bin/bash
#SBATCH --job-name=rcomplex
#SBATCH --cpus-per-task=1
#SBATCH --partition=cpun-2xlg
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/rcomplex_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python notebooks/ice_public/plot_r_complex_compare.py --sca 1 7 16 --tiles 136 0 255 \
  --out /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/ice_public/r_complex_compare
