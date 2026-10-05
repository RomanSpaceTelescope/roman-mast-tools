#!/bin/bash
# Runs after the L1 array (afterany): writes l1_summary.csv (one row per SCA
# file: ok / failed / missing, pipeline minutes, peak memory, romancal
# version, CRDS context), retry.txt (tasks to rerun with submit_l1.sh
# --retry) and the cal_files.txt lists roman-phot reads.
#SBATCH --job-name=roman-l1-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
set -euo pipefail
: "${MANIFEST:?}" "${ROMAN_PHOT_ENV:?}"
source "$ROMAN_PHOT_ENV"
roman-l1-batch report --manifest "$MANIFEST"
