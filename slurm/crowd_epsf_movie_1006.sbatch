#!/bin/bash
# CrowdPhot ePSF (3000 stars, SNR>=50) of SCA01, program 1006 F106: visits 0100601001001003001..049 (one exposure each), one per array task.
# PFX=<16-digit visit prefix> (default 0100601001001003, the tight grid; 0100601002001003 = the wide grid, 44 dithers: sbatch --array=1-44%12).
# Fluxes are refit with the SCA's own ePSF (--crowdphot-refit-epsf), not the CRDS model.
# IMG=data|dumo selects --crowdphot-image (default data). Job 45799 failed: the 16-digit visit id matches nothing.
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; IMG=dumo sbatch --export=ALL slurm/crowd_epsf_movie_1006.sbatch
#SBATCH --job-name=crowd-epsf-movie
#SBATCH --partition=cpun-2xlg
#SBATCH --array=1-49%12
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/crowd_epsf_movie_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_movie/${IMG:-data}
VID=${PFX:-0100601001001003}$(printf %03d "$SLURM_ARRAY_TASK_ID")
mkdir -p "$ROOT"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
roman-phot --config "$ROOT/config.ini" --visit-id "$VID" --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image "${IMG:-data}" --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf
