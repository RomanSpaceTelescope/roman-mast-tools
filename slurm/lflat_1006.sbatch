#!/bin/bash
# Program 1006: re-download ALL MAST L4 catalogs (program not finished -> --overwrite), then roman-lflat on them.
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/lflat_1006.sbatch
#SBATCH --job-name=lflat-1006
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01006
roman-l4 fetch --program 1006 --no-dark --overwrite --workers 8
roman-lflat fit $R/l4 --title "1006 L4 L-flat"
