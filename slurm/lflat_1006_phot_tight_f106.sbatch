#!/bin/bash
# Spot check, tight-grid exposures only (53, list in slurm/lflat_1006_tight_f106.txt): roman-lflat on the roman-phot catalogs, F106.
# Tight = pointing offsets within +-300" (notes/figures/lflat_1006_dithers.csv). Compare with the L4 fit.
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/lflat_1006_phot_tight_f106.sbatch
#SBATCH --job-name=lflat-1006-phot-tight-f106
#SBATCH --partition=mem-lg      # cpun-2xlg was full (2026-11-12); mem-lg nodes: 8 CPU, ~121 GB
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01006
roman-lflat fit $(cat slurm/lflat_1006_tight_f106.txt) --filters F106 --out-dir $R/analysis/lflat_phot_tight --title "1006 roman-phot L-flat, tight dithers"
