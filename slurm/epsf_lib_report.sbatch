#!/bin/bash
# Runs after the ePSF-library array (afterany): writes LIB/report/ (zones,
# exposures, rejected CSVs and the ePSF grid PNG per filter, history.csv)
# from every pair that built, plus epsf_summary.csv (one row per pair: ok /
# empty / failed / missing, seconds, peak memory) and retry.txt (tasks to
# rerun with submit_epsf_lib.sh --retry) in the run folder.
#SBATCH --job-name=roman-epsf-lib-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
: "${MANIFEST:?}" "${ROMAN_PHOT_ENV:?}"
source "$ROMAN_PHOT_ENV"
roman-epsf-lib-batch report --manifest "$MANIFEST"
