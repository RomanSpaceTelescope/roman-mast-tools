#!/bin/bash
#SBATCH -J p1089p44view
#SBATCH -p mem-lg
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=100G
#SBATCH -t 04:00:00
#SBATCH -o _runs/p1089p44view_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=s3-nexus/01089/mosaics/pass44; J=$D/p1089_pass44_mosaic_color.json
# box 16.5' half-width around 13:29:52.975 +47:13:37.98 (covers the rotated 1795"x933" Pixel Clarity view)
roman-zoom --color-json $J $D --near 202.47073 47.22722 --radius 16.5 --usm 15,1 \
  --format png,html --png-bin 2,4 --name p1089_pass44_view_usm15 --out-dir $D/zoom_view_usm15
