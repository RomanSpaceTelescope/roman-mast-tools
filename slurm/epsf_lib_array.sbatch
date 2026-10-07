#!/bin/bash
# One array task = CHUNK (filter, SCA) pairs (default 1) of a
# roman-epsf-lib-batch manifest: build their 9 zone ePSFs into LIB/epsf/.
# Submitted by submit_epsf_lib.sh, which sets --array, --output and
# MANIFEST; CPUS / MEM / TIME / PARTITION there override the defaults below.
#
# Sizing (devcontainer, 2026-10-06, one core): 20-35 s per pair whatever
# the number of stars (the ePSF build uses at most 200 per zone); peak
# memory ~0.25 GB for 1,650 stars on the SCA, ~0.9 GB for 83,000 (the star
# stamps are all read at once, ~8 kB each). Per-pair time and memory land in
# status/ and epsf_summary.csv.
#SBATCH --job-name=roman-epsf-lib
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --requeue
set -euo pipefail
: "${MANIFEST:?MANIFEST must be set (submit_epsf_lib.sh does this)}"
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

echo "[$(date -u +%FT%TZ)] task ${SLURM_ARRAY_TASK_ID} on $(hostname): ${SLURM_CPUS_PER_TASK:-1} CPU(s)"
roman-epsf-lib-batch run --manifest "$MANIFEST" --index "$SLURM_ARRAY_TASK_ID"
