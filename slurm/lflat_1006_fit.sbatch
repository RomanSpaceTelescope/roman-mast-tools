#!/bin/bash
# Program 1006: roman-lflat fit on the already-fetched L4 folders (fetch done by lflat_1006.sbatch, job 44273).
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/lflat_1006_fit.sbatch
#SBATCH --job-name=lflat-1006-fit
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
roman-lflat fit /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01006/l4 --title "1006 L4 L-flat"
