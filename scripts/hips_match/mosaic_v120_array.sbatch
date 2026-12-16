#!/bin/bash
# 1060 + 1061 filter mosaics from the reprocessed L2s (romancal 1.2.0 / roman_0104),
# one filter per task, few at a time so MAST isn't flooded.
# Non-F062 groups: sbatch --array=0-6%2 (cpun-2xlg). F062: TASK=f062_1060|f062_1061 (mem-big-st, RAM scratch).
#SBATCH --job-name=mos-v120
#SBATCH --exclusive
#SBATCH --ntasks=1
#SBATCH --mem=0
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --output=/home/mrizzo/roman-mast-tools/slurm/_runs/sbatch/slurm-%x-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
O60=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch2/mosaics/sky-anchor-plane-v120
O61=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch3/mosaics/sky_anchor_plane_v120
P60=(--program 1060 --group-by filter --grid-from roman-grids/p1060.json --out-dir $O60)
P61=(--program 1061 --group-by filter --optical-element '!= GRISM' --grid-from roman-grids/p1061.json --out-dir $O61)
COMMON=(--bin 1 --no-png --max-mpix 1000 --sky overlap --sky-anchor plane)
# group numbers from `roman-mosaic --list`: 1060: 1 F213, 2 F062, 3 F158, 4 F146; 1061: 1 F213, 2 F062, 3 F106, 4 F158, 5 F146
case "${TASK:-${SLURM_ARRAY_TASK_ID}}" in
  0) A=("${P60[@]}" --groups 1) ;;   # 1060 F213
  1) A=("${P60[@]}" --groups 3) ;;   # 1060 F158
  2) A=("${P60[@]}" --groups 4) ;;   # 1060 F146
  3) A=("${P61[@]}" --groups 1) ;;   # 1061 F213
  4) A=("${P61[@]}" --groups 3) ;;   # 1061 F106
  5) A=("${P61[@]}" --groups 4) ;;   # 1061 F158
  6) A=("${P61[@]}" --groups 5) ;;   # 1061 F146
  f062_1060) A=("${P60[@]}" --groups 2 --scratch-dir /dev/shm) ;;
  f062_1061) A=("${P61[@]}" --groups 2 --scratch-dir /dev/shm) ;;
esac
# exclusive node: remove scratch left by killed roman-mosaic runs (they do not clean up)
for d in /tmp/roman_mosaic_* /dev/shm/roman_mosaic_*; do [ -O "$d" ] && rm -rf "$d"; done 2>/dev/null || true
df -h /tmp /dev/shm | tail -n 2
echo "task ${TASK:-$SLURM_ARRAY_TASK_ID} on $(hostname): roman-mosaic ${A[*]} ${COMMON[*]}"
srun --ntasks=1 roman-mosaic "${A[@]}" "${COMMON[@]}"
