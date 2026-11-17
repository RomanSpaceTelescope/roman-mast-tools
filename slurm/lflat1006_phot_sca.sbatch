#!/bin/bash
# Program 1006 L-flat input, ONE SCA per task (split of slurm/lflat1006_phot.sbatch so tasks fit small nodes).
# Array index = row of the visit list (one exposure); the SCA is fixed per submission: SCA=1..18.
# Each SCA writes to its own root $ROOT/_sca/scaNN/ (no clobbering of the exposure-level CSVs);
# slurm/lflat1006_merge_sca.py then builds the usual $ROOT/01006/exposures/<label>/ folder.
# Sizing from 216 finished exposures (timing.json): SCA wall p50 19 min / max 42 min,
# worker peak RSS p99 17.6 GB + Julia ~5-6.6 GB  ->  2 CPUs, 26 GB, 2 h.
# Submit (notes/lflat1006_sca_split_2026-11-15.md):
#   for s in $(seq 1 18); do IMG=dumo SCA=$s sbatch --partition=cpu-lg,mem-lg,cpun-2xlg slurm/lflat1006_phot_sca.sbatch; done
#SBATCH --job-name=lf1006-sca
#SBATCH --array=1-744%20
#SBATCH --cpus-per-task=2
#SBATCH --mem=26G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/_runs/sbatch/lf1006_sca_%x_%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
export ROMAN_CROWDPHOT_PROJECT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_cp59/julia_project
EP=${EP:-1}; SUF=$([ "$EP" = 1 ] || echo _ep$EP); LIST=slurm/lists/lflat1006${SUF:+_ep$EP}_vids.txt
ROOT=${ROOT_OVERRIDE:-/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59$SUF/${IMG:?set IMG=data or dumo}}
NN=$(printf '%02d' "${SCA:?set SCA=1..18}")
# The list can be rewritten while tasks start (seen 2026-11-15 06:00): retry the read.
for i in 1 2 3 4 5 6; do VID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $LIST 2>/dev/null || true); [ -n "$VID" ] && break; sleep 10; done
[ -n "$VID" ] || { echo "no VID for row $SLURM_ARRAY_TASK_ID in $LIST"; exit 1; }
# Skip if the whole-exposure run already finished this exposure (timing.json = done marker).
if ls "$ROOT"/01006/exposures/${VID}_*/*_timing.json >/dev/null 2>&1; then echo "skip $VID: full run done"; exit 0; fi
SROOT=$ROOT/_sca/sca$NN
if ls "$SROOT"/01006/exposures/${VID}_*/*_timing.json >/dev/null 2>&1; then echo "skip $VID sca$NN: done"; exit 0; fi
mkdir -p "$SROOT"
[ -f "$SROOT/config.ini" ] || printf '[paths]\noutput_root = %s\n' "$SROOT" > "$SROOT/config.ini"
echo "task $SLURM_ARRAY_TASK_ID IMG=$IMG VID=$VID SCA=$NN host=$(hostname)"
roman-phot --config "$SROOT/config.ini" --visit-id "$VID" --exposures 1 --scas "$SCA" --workers 1 \
  --crowdphot on --crowdphot-image "$IMG" --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf
