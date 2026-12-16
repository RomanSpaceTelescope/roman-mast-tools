#!/bin/bash
#SBATCH -J p1089p43
#SBATCH -p mem-lg
#SBATCH -N 1 -n 1 -c 8
#SBATCH -t 2:00:00
#SBATCH -o _runs/p1089p43_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=s3-nexus/01089/mosaics/pass43
# 6' x 6' box centred on 12:01:54.523 -18:52:44.21 (radius 3'), USM sigma 15 px x1, PNG only
roman-zoom --color-json $D/p1089_pass43_mosaic_color.json $D --usm 15,1 --format png \
  --near 180.4771792 -18.8789472 --radius 3 --name p1089_pass43_box6arcmin_usm15 --out-dir $D/png_box6
