#!/bin/bash
# Stage C + D: merge, cluster, light curves, figures.  sbatch --dependency=afterok:<diff jobs> ...
#SBATCH --job-name=sn1084-events
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=3:00:00
#SBATCH --output=scripts/sn1084/logs/events-%j.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
python scripts/sn1084/events.py "$@"
python scripts/sn1084/plots.py
