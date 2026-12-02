#!/bin/bash
#SBATCH --job-name=sn1084-l2stamp
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --output=scripts/sn1084/logs/l2stamp-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/stamp_l2.py --task-index "$SLURM_ARRAY_TASK_ID" --ntasks 8
