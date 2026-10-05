#!/bin/bash
# One array task = CHUNK SCA files (default 1) of a roman-l1-batch manifest:
# download the L1 ramp, run romancal's ExposurePipeline on it in a child
# process, move the products into place. Submitted by submit_l1.sh, which
# sets --array, --output and MANIFEST; CPUS / MEM / TIME / PARTITION there
# override the defaults below.
#
# Sizing (program 1024: 16-resultant ramps, 0.5 GB each, ~23 s to download):
# not yet measured on a full ramp. A 6-resultant ramp needed ~3.5 GB without
# refpix (issue #33); refpix and more resultants need more, hence 32G. Each
# SCA file's peak memory and pipeline time land in status/ and
# l1_summary.csv; size the full run from a --limit 1 test.
# Scratch: one ramp (~0.5 GB) at a time in TMPDIR (ROMAN_SCRATCH in env.sh).
#SBATCH --job-name=roman-l1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --requeue
set -euo pipefail
: "${MANIFEST:?MANIFEST must be set (submit_l1.sh does this)}"
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

if [[ -n "${ROMAN_SCRATCH:-}" ]]; then
    export TMPDIR="$ROMAN_SCRATCH/roman-l1-${SLURM_JOB_ID}"
    mkdir -p "$TMPDIR"
    trap 'rm -rf "$TMPDIR"' EXIT
fi

echo "[$(date -u +%FT%TZ)] task ${SLURM_ARRAY_TASK_ID} on $(hostname): ${SLURM_CPUS_PER_TASK} CPUs, TMPDIR=${TMPDIR:-/tmp}"
roman-l1-batch run --manifest "$MANIFEST" --index "$SLURM_ARRAY_TASK_ID"
