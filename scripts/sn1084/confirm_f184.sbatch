#!/bin/bash
# F184 forced photometry at the F158 gold positions.  sbatch --dependency=afterok:<F184 epochs> ...
#SBATCH --job-name=sn1084-f184conf
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=scripts/sn1084/logs/confirm184-%j.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/confirm_f184.py "$@"
