#!/bin/bash
#SBATCH --job-name=sn1084-vetl2
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=scripts/sn1084/logs/vetl2-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/vet_l2.py --task-index "$SLURM_ARRAY_TASK_ID" --ntasks 16
