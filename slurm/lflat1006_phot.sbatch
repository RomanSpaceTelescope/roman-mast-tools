#!/bin/bash
# Program 1006 full L-flat input: roman-phot --crowdphot (CrowdPhot.jl #59 project, own-ePSF refit) on ALL 18 SCAs,
# all 8 filters, tight (visit 010060100100100v, 49 exp) + wide (010060100200100v, 44 exp) grids.
# One array task = one exposure (row of slurm/lists/lflat1006_vids.txt, 744 rows). IMG=data|dumo.
# Same options as slurm/cp59_phot.sbatch (validated on SCA01 F106, notes/cp59_crowdphot_lflat_2026-11-14.md).
#SBATCH --job-name=lf1006-phot
# Partition is not set here: pass it at submit time, e.g. sbatch --partition=cpun-2xlg ...
# (a comma list is allowed; SLURM starts the task on whichever partition has room).
#SBATCH --array=1-744%7
#SBATCH --cpus-per-task=36
#SBATCH --mem=180G
#SBATCH --time=12:00:00
#SBATCH --output=slurm/_runs/sbatch/lf1006_phot_%x_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
export ROMAN_CROWDPHOT_PROJECT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_cp59/julia_project
# EP=execution plan (default 1). EP>1: output lflat_1006_cp59_ep$EP, list slurm/lists/lflat1006_ep$EP_vids.txt (make with slurm/lflat1006_make_list.sh $EP).
EP=${EP:-1}; SUF=$([ "$EP" = 1 ] || echo _ep$EP); LIST=slurm/lists/lflat1006${SUF:+_ep$EP}_vids.txt
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59$SUF/${IMG:?set IMG=data or dumo}
VID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $LIST)
mkdir -p "$ROOT"
[ -f "$ROOT/config.ini" ] || printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
echo "task $SLURM_ARRAY_TASK_ID IMG=$IMG VID=$VID"
roman-phot --config "$ROOT/config.ini" --visit-id "$VID" --exposures 1 \
  --crowdphot on --crowdphot-image "$IMG" --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf
