#!/bin/bash
# per-exposure L2 photometry at a few positions; args go to l2_points.py (e.g. --filter F184 --cids ...)
#SBATCH --job-name=sn1084-l2pts
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --output=scripts/sn1084/logs/l2pts-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/l2_points.py --task-index "$SLURM_ARRAY_TASK_ID" --ntasks 8 "$@"
