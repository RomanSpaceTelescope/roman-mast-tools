#!/bin/bash
# Rebuild the F184 self-cal pattern (the one saved on 2026-11-08 into patterns_20261108 was
# overwritten by the F158 run of the same command).  Same command as the deep F184 mosaic, own folder.
#SBATCH --job-name=sn1084-selfcal184
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=18
#SBATCH --mem=64G
#SBATCH --time=14:00:00
#SBATCH --output=scripts/sn1084/logs/selfcal184-%j.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
roman-mosaic --program 1084 --optical-element F184 --group-by filter --destripe \
  --selfcal --selfcal-save $ROOT/mosaics_selfcal/patterns_F184 \
  --grid-from roman-grids/p01084.json --bin 8 --no-png --no-hips --max-mpix 2000 \
  --out-dir $ROOT/transients_F184/deep
