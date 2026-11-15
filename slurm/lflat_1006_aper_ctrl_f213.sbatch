#!/bin/bash
# Program 1006, F213, 53 tight-grid exposures, roman-phot catalogs: control run (flux_aper without dumo) for the dumo comparison: does data+dumo lower the star scatter?
# Control for aper_dumo: --flux aper (flux_aper, no dumo), same exposures and cuts.
# Usage: source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/lflat_1006_dumo_f213.sbatch
#SBATCH --job-name=lflat-1006-aper
#SBATCH --partition=mem-lg
#SBATCH --array=0-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/slurm-%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01006
FLUXES=(aper)
FL=${FLUXES[$SLURM_ARRAY_TASK_ID]}
roman-lflat fit $(cat slurm/lflat_1006_tight_f213.txt) --filters F213 --flux $FL \
    --out-dir $R/analysis/lflat_phot_tight_F213_$FL --title "1006 F213 roman-phot tight, flux=$FL"
