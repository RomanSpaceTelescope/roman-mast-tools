#!/bin/bash
# Stage B: one task per mosaic tile (4096x4096 px, ~113 tiles). Extra args go to diff.py,
# e.g. --inject 300 for the completeness run.
#   N=$(wc -l < scripts/sn1084/tiles.txt)   # 113 tiles of the p01084 grid
#   sbatch --array=0-$((N-1))%40 scripts/sn1084/diff.sbatch              # detection
#   sbatch --array=0-$((N-1))%40 scripts/sn1084/diff.sbatch --inject 300 # injections
#SBATCH --job-name=sn1084-diff
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --output=scripts/sn1084/logs/diff-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/diff.py --tile-list scripts/sn1084/tiles.txt --task-index "$SLURM_ARRAY_TASK_ID" "$@"
