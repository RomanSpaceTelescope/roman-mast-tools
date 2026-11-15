#!/bin/bash
# ePSF from CrowdPhot's own stars, data vs data+dumo, program 1006 F106 SCA01, exposure 0100601001001003001_0001.
# 4 array tasks = {data,dumo} x {base: 300 stars cap, SNR>=50 | deep: 3000 stars cap, SNR>=50}.
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/crowd_epsf_dumo_1006.sbatch
#SBATCH --job-name=crowd-epsf-dumo
#SBATCH --partition=cpun-2xlg
#SBATCH --array=0-3
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/crowd_epsf_dumo_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
IMAGES=(data dumo data dumo)
MODES=(base base deep deep)
IMG=${IMAGES[$SLURM_ARRAY_TASK_ID]}; MODE=${MODES[$SLURM_ARRAY_TASK_ID]}
if [ "$MODE" = base ]; then STARS=300; SNR=50; else STARS=3000; SNR=50; fi
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_dumo/${IMG}_${MODE}
mkdir -p "$ROOT"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
roman-phot --config "$ROOT/config.ini" --visit-id 0100601001001003001 --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image "$IMG" \
  --crowdphot-epsf-stars "$STARS" --crowdphot-epsf-min-snr "$SNR" --crowdphot-epsf-cycles 2
