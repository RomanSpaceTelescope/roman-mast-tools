#!/bin/bash
#SBATCH --job-name=color1084deep
#SBATCH --partition=mem-lg
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --time=04:00:00
#SBATCH --output=scripts/color1084deep/render-%j.out
source ~/env.sh; conda activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
D=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211
python scripts/color1084deep/render_png.py $D $D/p1084_1deg_mosaic_color.json $D/p1084_1deg_mosaic_color 8 4 1
