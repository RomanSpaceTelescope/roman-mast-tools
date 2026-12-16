#!/bin/bash
#SBATCH --job-name=orion-render
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
O=notes/figures/orion1083; BASE=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01083/mosaics_clean/snapshot_mosaic_color2.json
python scripts/orion1083/render_bin8.py $O/fitsat.json $BASE $O/render_full.png
python scripts/orion1083/render_bin8.py $O/fitsat.json $BASE $O/render_zoom.png ${ZOOM:-2600 4600 3000 5000} 1
