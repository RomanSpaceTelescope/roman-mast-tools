#!/bin/bash
# Program 1006, F213 only: L4 catalogs converted with the 0.4" aperture flux (not PSF), then roman-lflat fit.
# Compare with the PSF-flux fit (slurm/lflat_1006_fit.sbatch): F213 scatter 28.8 -> 22.7 mmag.
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/lflat_1006_aper04_f213.sbatch
#SBATCH --job-name=lflat-1006-aper04
#SBATCH --partition=mem-lg      # cpun-2xlg was full (2026-11-12); mem-lg nodes: 8 CPU, ~121 GB
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=08:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01006
S=$R/_stage_f213                       # staging "program dir": only the F213 catalogs, symlinked
mkdir -p $S/l2
for f in $R/l2/*_f213_cat.parquet; do ln -sf "$f" $S/l2/; done
echo "staged $(ls $S/l2 | wc -l) catalogs"
roman-l4 convert $S --star-flux aper04 --out-dir $R/l4_aper04
roman-lflat fit $R/l4_aper04 --filters F213 --title "1006 F213 L4 aper04 L-flat"
