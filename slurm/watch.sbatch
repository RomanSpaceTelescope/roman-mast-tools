#!/bin/bash
# Continuous mode where scrontab isn't available: run one submit.sh cycle,
# then queue this script again to start INTERVAL later. Start it once, from
# the repo root:
#   sbatch --export=ALL,ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/watch.sbatch --days 2 \
#       --epsf-lib-add /home/mrizzo/roman-mast-tools/s3-nexus/analysis/epsf_lib -- --crowdphot auto --gaia
#   (do not add --no-stpsf: it drops the STPSF aperture correction, flux_aper ~17 % low;
#    notes/ice_v4_scorecard_1043_2026-12-01.md §6)
# Stop it:
#   scancel --name=roman-phot-watch
# Knobs (env): INTERVAL (default 3hours; any sbatch --begin=now+... offset),
# ROMAN_PHOT_SLURM_DIR (default $SLURM_SUBMIT_DIR/slurm), plus submit.sh's
# CHUNK / THROTTLE / PARTITION.
#SBATCH --job-name=roman-phot-watch
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=04:00:00
#SBATCH --output=roman-phot-watch-%j.out
set -o pipefail
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
: "${ROMAN_PHOT_OUTPUT_ROOT:?env.sh must set ROMAN_PHOT_OUTPUT_ROOT}"
INTERVAL="${INTERVAL:-3hours}"
# sbatch runs a spooled copy of this file, so find slurm/ via the submit dir.
SLURM_DIR="${ROMAN_PHOT_SLURM_DIR:-$SLURM_SUBMIT_DIR/slurm}"
RUN_ROOT="${RUN_ROOT:-$ROMAN_PHOT_OUTPUT_ROOT/_runs}"
mkdir -p "$RUN_ROOT"

# Queue the next run before this cycle, so a failed cycle doesn't end the
# chain. Skip it if one is already pending (e.g. the watcher was started twice).
if [[ -z "$(squeue -h -u "$USER" -n roman-phot-watch -t PENDING -o %i)" ]]; then
    sbatch --begin="now+$INTERVAL" --output="$RUN_ROOT/watch-%j.out" \
        "$SLURM_DIR/watch.sbatch" "$@"
else
    echo "watch.sbatch: a later run is already pending; not queueing another"
fi

"$SLURM_DIR/submit.sh" "$@"
