#!/bin/bash
# Same as slurm/crowd_epsf_movie_1006.sbatch (tight grid, SCA01 F106, own-ePSF, streamed from MAST) but with CrowdPhot.jl #59 via ROMAN_CROWDPHOT_PROJECT.
# PFX=0100601002001003 selects the wide grid (array 1-44). IMG=data|dumo. Output: experiments/crowd_epsf_cp59/$IMG. Compare with experiments/crowd_epsf_movie/$IMG.
#SBATCH --job-name=cp59-phot
#SBATCH --partition=cpun-2xlg
#SBATCH --array=1-49%12
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/cp59_phot_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
X=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_cp59
export ROMAN_CROWDPHOT_PROJECT=$X/julia_project
ROOT=$X/${IMG:-data}
VID=${PFX:-0100601001001003}$(printf %03d "$SLURM_ARRAY_TASK_ID")
mkdir -p "$ROOT"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
roman-phot --config "$ROOT/config.ini" --visit-id "$VID" --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image "${IMG:-data}" --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf
