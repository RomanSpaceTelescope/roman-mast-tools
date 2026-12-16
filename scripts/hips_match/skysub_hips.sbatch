#!/bin/bash
#SBATCH --job-name=hips-skysub
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --array=0-8
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/skysub_%A_%a.out
# Display-only sky removal on every filter HiPS of 1060 and 1061 (notes/hips_color_match §12)
cd /home/mrizzo/roman-mast-tools
M60=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch2/mosaics/sky-anchor-plane-v120
M61=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch3/mosaics/sky_anchor_plane_v120
L=("$M60 n1316 F062_n36" "$M60 n1316 F146_n18" "$M60 n1316 F158_n18" "$M60 n1316 F213_n18"
   "$M61 a3128 F062_n36" "$M61 a3128 F106_n18" "$M61 a3128 F146_n18" "$M61 a3128 F158_n18" "$M61 a3128 F213_n18")
read M D F <<< "${L[$SLURM_ARRAY_TASK_ID]}"
python scripts/hips_match/skysub_hips.py $M/filter_$F/filter_${F}_hips /home/mrizzo/roman-mast-tools/notes/figures/hips_match/v120/$D/sky_${F%_*}_deg2.json $M/skysub/filter_${F}_hips --workers 16
