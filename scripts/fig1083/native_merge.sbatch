#!/bin/bash
#SBATCH --job-name=snap1083-merge
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=60G
#SBATCH --time=02:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
O=/home/mrizzo/roman-mast-tools/s3-nexus/01083/mosaics_clean; J=notes/figures/orion1083/orion1083_match_gigaviewer.json
# figure cache at bin 8-equivalent? no: bin 4 RGB -> fig cache binned to 8 (6912 px); matplotlib antialiases the rest
python scripts/fig1083/native_rgb.py merge --ntasks 16 --bin 4 --fig-bin ${FIGBIN:-8} --unsharp 22 1.0 --cache $O/snapshot_rgb_cache_native_full.npz
for DPI in 300 600; do
python scripts/fig1083/snapshot_figure.py --png --native --figw 7 --font 9 --color-json $J --core-fill --interp antialiased \
  --bar 20 --bar-corner br --compass-corner tr --fp-true tl --small-corner br --ra-tick 1 --dec-tick 10 \
  --dpi $DPI --png-dpi $DPI --rgb-cache $O/snapshot_rgb_cache_native_full.npz --out $O/snapshot_figure_script_native_full_${DPI}dpi.pdf
done
