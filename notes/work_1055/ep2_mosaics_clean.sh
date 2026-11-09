#!/bin/bash
# M13 EP2 mosaics again, with --clean (default on in branch mosaic-clean-default, worktree
# .claude/worktrees/mosaic-clean; PR #219 code). Same grid as ep2_mosaics.sh. Outputs mosaics_clean/.
set -euo pipefail
R=/home/mrizzo/roman-mast-tools
cd $R/.claude/worktrees/mosaic-clean
source ~/env.sh
export MAST_API_TOKEN="$(cat $R/mast_api_token.txt)"
B=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_ep2
M=$B/mosaics_clean; L=$M/logs; mkdir -p $L
GRID=$B/mosaics/grid_sca14.json
NEAR="--near 250.4234 36.4615 --radius 3.75"
COMMON="--program 1055 --group-by filter --north-up --sky overlap $NEAR --workers 4"
TS1=$(for o in 004 005 006 007 008 009 010 011 012 013; do printf '0105501001001%s*,' $o; done)
TS2=$(for o in 008 009 010 011 012 013 014 015; do printf '0105502001001%s*,' $o; done)
SB="sbatch --parsable -p cpu-lg --cpus-per-task=4 --mem=32G --time=08:00:00 --export=ALL"
for f in F062 F087 F106 F129 F146 F158 F184 F213; do
  $SB --job-name=m13mosc-$f-ep2 --output=$L/ep2_${f}_%j.out --wrap \
    "python -m roman_mosaic $COMMON --execution-plan 2 --filter $f --exclude-visit-id '${TS2%,}' --grid-from $GRID --out-dir $M/ep2"
done
for f in F087 F146 F158 F213; do
  $SB --job-name=m13mosc-$f-ep12 --output=$L/ep12_${f}_%j.out --wrap \
    "python -m roman_mosaic $COMMON --filter $f --exclude-visit-id '${TS1}${TS2%,}' --grid-from $GRID --out-dir $M/ep1ep2"
done
