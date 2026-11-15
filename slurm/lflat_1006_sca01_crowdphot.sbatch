#!/bin/bash
# SCA01 L-flat of program 1006 F106 from the CrowdPhot own-ePSF fluxes of the close-dither visits (jobs 45903 data / 45904 dumo).
# Only exposures whose phot_method contains "own-ePSF" (lists slurm/lflat_1006_sca01_{data,dumo}.txt); CrowdPhot failures are left out.
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch --array=0-1 slurm/lflat_1006_sca01_crowdphot.sbatch
#SBATCH --job-name=lflat-sca01-cp
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=04:00:00
#SBATCH --output=slurm/_runs/sbatch/lflat_1006_sca01_cp_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
IMG=$(echo data dumo | cut -d' ' -f$((SLURM_ARRAY_TASK_ID+1)))
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_movie/lflat_$IMG
roman-lflat fit $(cat slurm/lflat_1006_sca01_$IMG.txt) --filters F106 --flux corrected \
  --title "1006 F106 SCA01 CrowdPhot own-ePSF ($IMG)" --out-dir $OUT
