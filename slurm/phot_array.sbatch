#!/bin/bash
# One array task = one manifest chunk (CHUNK exposures, 18 SCAs each).
# Submitted by submit.sh, which sets --array, --output and MANIFEST.
#
# Sizing (crowded simulated field, 2026-09 measurements): one worker per
# SCA peaks at ~2 GB and takes 60-90 s of one core, so 18 CPUs finish an
# exposure in roughly the slowest SCA's time. Keep ~3 GB/CPU.
# Crowded fields / CrowdPhot (2026-10, 1019 F213) OOM-killed at 60G: ~6 GB/CPU.
#SBATCH --job-name=roman-phot
#SBATCH --cpus-per-task=18
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --requeue
set -euo pipefail
: "${MANIFEST:?MANIFEST must be set (submit.sh does this)}"
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

echo "[$(date -u +%FT%TZ)] task ${SLURM_ARRAY_TASK_ID} on $(hostname): ${SLURM_CPUS_PER_TASK} CPUs"
# --workers defaults to SLURM_CPUS_PER_TASK (capped by --mem-per-worker vs SLURM_MEM_PER_NODE).
roman-phot-batch run --manifest "$MANIFEST" --index "$SLURM_ARRAY_TASK_ID"
