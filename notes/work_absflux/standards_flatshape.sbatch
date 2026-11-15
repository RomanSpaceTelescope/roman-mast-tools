#!/bin/bash
#SBATCH -p mem-int,mem-med
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH -J stdflat
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatshape/flatshape-%j.out
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
~/.conda/envs/roman-mast-tools/bin/python -I notes/work_absflux/standards_flatshape.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatcorr/standards_ice_v3.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatcorr/standards_bol_summary.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/cog/standards_cog_summary.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/flatshape
