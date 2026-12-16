#!/bin/bash
# 1061 filter mosaics from the new L2s: one submit_groups.sh per filter (a small
# MAST search each; the whole-program search timed out on 2026-12-06).
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export ROMAN_SCRATCH=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/tmp/mosaic_scratch CPUS=8 MEM=60G TIME=10:00:00
for f in F213 F106 F158 F146 F062; do
  echo "[$(date -u +%FT%TZ)] $f"
  slurm/submit_groups.sh roman-mosaic --program 1061 --filter $f --group-by filter \
    --grid-from roman-grids/p1061.json --bin 1 --no-png --max-mpix 1000 \
    --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/scratch3/mosaics/sky_anchor_plane_v120 \
    --sky overlap --sky-anchor plane 2>&1 | grep -E "submit_groups|groups? |error|Error" | tail -n 3
done
