#!/bin/bash
#SBATCH -J render087
#SBATCH -p mem-big-st
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=400G
#SBATCH -t 6:00:00
#SBATCH -o _runs/render087_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_clean_f087box_20261215; mkdir -p $R/render
python scripts/color1084/render_box_usm.py $R $R/render/color5_clean_usm15_F087box_bin1.png 15 1.0
