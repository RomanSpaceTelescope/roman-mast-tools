#!/bin/bash
# Stage A of the 1084 transient search: one F158 mosaic per execution plan (= epoch),
# all on the shared p01084 grid, so pixel (x, y) is the same sky in every epoch.
# Same processing as the deep n185 mosaic, but the self-cal pattern is *reused*
# (--selfcal-from) instead of re-measured, so every epoch gets the same detector pattern.
#
#   source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
#   sbatch scripts/sn1084/epoch_mosaics.sbatch
#SBATCH --job-name=sn1084-epoch
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=18
#SBATCH --mem=64G
#SBATCH --time=14:00:00
#SBATCH --array=0-7
#SBATCH --output=scripts/sn1084/logs/epoch-%A_%a.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
FILT=${FILT:-F158}                                   # F184: FILT=F184 PLANS_STR="2 3 5 6 8 9 10"
read -a PLANS <<< "${PLANS_STR:-2 4 5 6 8 9 10 12}"
SELFCAL=${SELFCAL:-patterns_20261108}                 # F184: patterns_F184
TROOT=${TROOT:-transients}                            # F184: transients_F184
P=${PLANS[$SLURM_ARRAY_TASK_ID]}
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
OUT=$ROOT/$TROOT/epochs/plan$(printf %02d $P)
mkdir -p "$OUT"
echo "plan $P -> $OUT  host $(hostname)  $(date -u)"
roman-mosaic --program 1084 --execution-plan "$P" --optical-element $FILT \
  --group-by filter --destripe \
  --selfcal-from $ROOT/mosaics_selfcal/$SELFCAL \
  --grid-from roman-grids/p01084.json \
  --tiles full --bin 8 --no-png --no-hips --max-mpix 2000 \
  --out-dir "$OUT"
echo "done $(date -u)"
