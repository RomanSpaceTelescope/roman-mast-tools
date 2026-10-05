#!/bin/bash
# One array task = one --group-by group of a roman-fits --stack or
# roman-mosaic command (manifest line SLURM_ARRAY_TASK_ID), or with
# submit_groups.sh --split one stage of a split mosaic (ref, part or merge). Submitted by
# submit_groups.sh, which sets --array, --output and MANIFEST; CPUS / MEM /
# TIME / PARTITION there override the defaults below.
#
# Sizing (roman-mosaic, program 1084 F158, 12 exposures, 2026-10-02): ~1.7 GB
# of memory plus memmap page cache, ~32 min, mostly MAST downloads (3 at a
# time by default). Memory doesn't grow with the number of exposures; time
# does (~2.7 min per exposure). Scratch: 18 bytes per mosaic pixel (9 GB
# for that group) in TMPDIR; set ROMAN_SCRATCH in env.sh to a big disk.
#SBATCH --job-name=roman-groups
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --requeue
set -euo pipefail
: "${MANIFEST:?MANIFEST must be set (submit_groups.sh does this)}"
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

# Accumulator memmaps (roman-mosaic, reprojected stacks) go to TMPDIR.
if [[ -n "${ROMAN_SCRATCH:-}" ]]; then
    export TMPDIR="$ROMAN_SCRATCH/roman-groups-${SLURM_JOB_ID}"
    mkdir -p "$TMPDIR"
    trap 'rm -rf "$TMPDIR"' EXIT
fi

echo "[$(date -u +%FT%TZ)] task ${SLURM_ARRAY_TASK_ID} on $(hostname): ${SLURM_CPUS_PER_TASK} CPUs, TMPDIR=${TMPDIR:-/tmp}"
# STAGE (ref / part / merge) is set for split runs (submit_groups.sh --split).
roman-group-batch run --manifest "$MANIFEST" --index "$SLURM_ARRAY_TASK_ID" \
    ${STAGE:+--stage "$STAGE"}
