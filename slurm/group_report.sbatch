#!/bin/bash
# Runs after the group array (afterany): writes groups_summary.csv (one row
# per group: ok / failed / missing / changed, minutes, peak memory, output
# folder) and retry.txt (tasks to rerun with submit_groups.sh --retry).
#SBATCH --job-name=roman-groups-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
set -euo pipefail
: "${MANIFEST:?}" "${ROMAN_PHOT_ENV:?}"
source "$ROMAN_PHOT_ENV"
roman-group-batch report --manifest "$MANIFEST"
