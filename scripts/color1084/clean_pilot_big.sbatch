#!/bin/bash
#SBATCH -J clean1084
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=150G
#SBATCH -t 12:00:00
#SBATCH --array=1-5
#SBATCH -o _runs/clean1084_%A_%a.out
# Pilot: same recipe as mosaics_full_satjump_20261212 but WITH --clean, on a 3.5'x2.5' box round the
# preview_center_bin1.png patch (RA 264.15286 Dec 73.13855). Group 1..5 = F184, F158, F129, F106, F087.
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_clean_pilot_20261214; mkdir -p $O
P=$R/mosaics_full_satjump_20261212/patterns
case $SLURM_ARRAY_TASK_ID in 1) F=filter_F184_n108;; 2) F=filter_F158_n213;; 3) F=filter_F129_n48;; 4) F=filter_F106_n24;; 5) F=;; esac
if [ -n "$F" ]; then SC="--selfcal-from $P/$F"; else SC="--selfcal --selfcal-mask strong"; fi
roman-mosaic --program 1084 --l2-dir $R/l2 --group-by filter --groups $SLURM_ARRAY_TASK_ID \
  --destripe $SC --sky overlap --sky-anchor plane --saturated-as-jump --clean \
  --grid-from roman-grids/p01084_20261210.json --near 264.15286 73.13855 --box 3.5 2.5 \
  --bin 1 --no-png --scratch-dir /scratch --workers 8 --out-dir $O
