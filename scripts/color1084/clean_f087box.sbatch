#!/bin/bash
#SBATCH -J clean087box
#SBATCH -p mem-big-st
#SBATCH -N 1 -n 1 -c 16
#SBATCH --mem=600G
#SBATCH -t 120:00:00
#SBATCH --array=1-5
#SBATCH -o _runs/clean087box_%A_%a.out
# 1084 mosaics WITH --clean over the F087 footprint box (58.4' x 49.0' on the 12-10 grid, centre RA 264.16462 Dec 73.10148);
# otherwise the recipe of mosaics_full_satjump_20261212. Group 1..5 = F184, F158, F129, F106, F087.
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
# local NVMe scratch if this node has it (mem-big-st: 5.2 TB /scratch), else RAM disk
if [ -d /scratch ] && [ -w /scratch ]; then SCR=/scratch; else SCR=/dev/shm; fi; echo "scratch: $SCR"; df -h $SCR
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_clean_f087box_20261215; mkdir -p $O
P=$R/mosaics_full_satjump_20261212/patterns
case $SLURM_ARRAY_TASK_ID in 1) F=filter_F184_n108;; 2) F=filter_F158_n213;; 3) F=filter_F129_n48;; 4) F=filter_F106_n24;; 5) F=;; esac
if [ -n "$F" ]; then SC="--selfcal-from $P/$F"; else SC="--selfcal --selfcal-mask strong"; fi
roman-mosaic --program 1084 --l2-dir $R/l2 --group-by filter --groups $SLURM_ARRAY_TASK_ID \
  --destripe $SC --sky overlap --sky-anchor plane --saturated-as-jump --clean \
  --grid-from roman-grids/p01084_20261210.json --near 264.16462 73.10148 --box 58.4 49.0 \
  --bin 1 --no-png --max-mpix 7000 --scratch-dir $SCR --workers 8 --out-dir $O
