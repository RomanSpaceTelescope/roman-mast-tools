#!/bin/bash
# M13 EP2 mosaics on the SCA 14 footprint (notes/m13_ep2_pipeline_2026-11-07.md).
# One shared north-up grid (written by the first job, read by the rest).
#   EP2 alone: 8 filters (obs 1-7, 16; 12 exposures each)
#   EP1+EP2:   F087, F158, F213 (16 + 12), F146 (EP1 obs 3 + EP2 obs 7 = 8 + 12)
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
B=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_ep2
M=$B/mosaics; L=$M/logs; mkdir -p $L
GRID=$M/grid_sca14.json
NEAR="--near 250.4234 36.4615 --radius 3.75"
COMMON="--program 1055 --group-by filter --north-up --sky overlap $NEAR --workers 4"
# time-series observations, never in a mosaic
TS1=$(for o in 004 005 006 007 008 009 010 011 012 013; do printf '0105501001001%s*,' $o; done)
TS2=$(for o in 008 009 010 011 012 013 014 015; do printf '0105502001001%s*,' $o; done)
SB="sbatch --parsable -p cpu-lg --cpus-per-task=4 --mem=32G --time=06:00:00 --export=ALL"

first=$($SB --job-name=m13mos-F158-ep2 --output=$L/ep2_F158_%j.out --wrap \
  "roman-mosaic $COMMON --execution-plan 2 --filter F158 --exclude-visit-id '${TS2%,}' --write-grid $GRID --out-dir $M/ep2")
echo "grid job $first"
for f in F062 F087 F106 F129 F146 F184 F213; do
  $SB --dependency=afterok:$first --job-name=m13mos-$f-ep2 --output=$L/ep2_${f}_%j.out --wrap \
    "roman-mosaic $COMMON --execution-plan 2 --filter $f --exclude-visit-id '${TS2%,}' --grid-from $GRID --out-dir $M/ep2"
done
for f in F087 F146 F158 F213; do
  $SB --dependency=afterok:$first --job-name=m13mos-$f-ep12 --output=$L/ep12_${f}_%j.out --wrap \
    "roman-mosaic $COMMON --filter $f --exclude-visit-id '${TS1}${TS2%,}' --grid-from $GRID --out-dir $M/ep1ep2"
done
