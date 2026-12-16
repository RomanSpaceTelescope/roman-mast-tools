#!/bin/bash
#SBATCH -J crop087
#SBATCH -N 1 -n 1 -c 4
#SBATCH --mem=60G
#SBATCH -t 01:00:00
#SBATCH -o _runs/crop087_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
D=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212/color_png
python scripts/color1084/crop_to_f087.py $D/color5_view_bin1_full.png $D/color5_F087footprint_bin1.png 34803.193 34529.921 scripts/color1084/stars_plane.json
