#!/bin/bash
# Runs after the array (afterany): aggregates timing JSONs, writes
# timing_report.txt / timing_stages.csv / run_summary.csv next to the
# manifest, and marks the run finished (report.done) so the next plan
# stops treating its exposures as claimed.
#SBATCH --job-name=roman-phot-report
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
: "${MANIFEST:?}" "${ROMAN_PHOT_ENV:?}"
source "$ROMAN_PHOT_ENV"
roman-phot-batch report --manifest "$MANIFEST"
