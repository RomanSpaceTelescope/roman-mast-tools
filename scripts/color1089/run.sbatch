#!/bin/bash
#SBATCH -J p1089usm
#SBATCH -p mem-big-st
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=300G
#SBATCH -t 12:00:00
#SBATCH -o _runs/p1089usm_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=s3-nexus/01089/mosaics/pass45; J=$D/p1089_pass_46_mosaic_color.json
# one command: full-res PNG (+ bin 4, 8) and the zoom pyramid, colours from Pixel Clarity, USM sigma 15 px x1
roman-zoom --color-json $J $D --usm 15,1 --format png,html,tiff --png-bin 4,8 --name p1089_pass46_color_usm15 --out-dir $D/zoom_usm15
