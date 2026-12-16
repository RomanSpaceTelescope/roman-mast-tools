#!/bin/bash
#SBATCH --job-name=lrgb-hips
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=16
#SBATCH --mem=56G
#SBATCH --time=01:00:00
#SBATCH --array=0-1
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/lrgb_%A_%a.out
# LRGB colour HiPS from the sky-subtracted filter HiPS (notes/hips_color_match §12). SAT env = colour saturation.
cd /home/mrizzo/roman-mast-tools
if [ $SLURM_ARRAY_TASK_ID = 0 ]; then
python scripts/hips_match/lrgb_hips.py /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/n1316/ngc1316_match_global_v120.json /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/n1316/scatter_o9.npz /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/n1316 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch2/mosaics/sky-anchor-plane-v120/ngc1316_lrgb_skysub_hips /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch2/mosaics/sky-anchor-plane-v120/skysub --sat ${SAT:-1.5}
else
python scripts/hips_match/lrgb_hips.py /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/a3128/abell3128_match_global_v120.json /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/a3128/scatter_o9.npz /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/a3128 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch3/mosaics/sky_anchor_plane_v120/abell3128_lrgb_skysub_hips /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch3/mosaics/sky_anchor_plane_v120/skysub --sat ${SAT:-1.5}
fi
