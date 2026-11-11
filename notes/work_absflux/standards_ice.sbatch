#!/bin/bash
#SBATCH -p mem-int,mem-med
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 1:00:00
#SBATCH -J stdice
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatcorr/standards_ice-%j.out
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
~/.conda/envs/roman-mast-tools/bin/python -I notes/work_absflux/standards_ice.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatcorr/standards_ratio_flatcorr_detections.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatcorr/standards_ice_v3.csv --version v3
