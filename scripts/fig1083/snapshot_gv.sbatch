#!/bin/bash
#SBATCH --job-name=snap1083-gv
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
O=/home/mrizzo/roman-mast-tools/s3-nexus/01083/mosaics_clean
python scripts/fig1083/snapshot_figure.py --png --native --figw 7 --font 9 \
  --color-json notes/figures/orion1083/orion1083_match_gigaviewer.json --core-fill --unsharp 22 1.0 \
  --bar 20 --bar-corner br --compass-corner tr --fp-true tl --small-corner br --ra-tick 1 --dec-tick 10 \
  --dpi 300 --png-dpi 300 \
  --rgb-cache $O/snapshot_rgb_cache_native_gv.npz --out $O/snapshot_figure_script_native_gv.pdf
