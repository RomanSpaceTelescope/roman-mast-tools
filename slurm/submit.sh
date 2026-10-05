#!/bin/bash
# One plan -> array -> report cycle. Safe to run repeatedly (cron/scrontab):
#   * exposures whose outputs are complete are skipped;
#   * exposures listed by a still-running cycle are skipped (report.done marks
#     a cycle finished; claims older than --stale-hours are ignored);
#   * flock stops two submit.sh instances planning at once.
#
# Usage:
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit.sh [plan args] [-- roman-phot args]
# Examples:
#   slurm/submit.sh --days 2                                   # continuous mode
#   slurm/submit.sh --program 340 --pass 1 -- --no-stpsf
#   slurm/submit.sh --s3-prefix s3://stpubdata/roman/nexus/soc_simulations/r00340/l2
#   slurm/submit.sh --program 1047 --reprocess   # redo done exposures in place
#                                                   (see README "Reprocessing")
#
# Knobs (env): RUN_ROOT (default $ROMAN_PHOT_OUTPUT_ROOT/_runs), CHUNK
# exposures per array task (default 8), THROTTLE max concurrent tasks
# (default 20 — also bounds concurrent MAST/S3 load), PARTITION.
#
# Continuous mode via scrontab (`scrontab -e`):
#   #SCRON --time=00:10:00 --job-name=roman-phot-cron
#   0 */3 * * * ROMAN_PHOT_ENV=/shared/roman/env.sh /shared/roman-mast-tools/slurm/submit.sh --days 2
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
: "${ROMAN_PHOT_OUTPUT_ROOT:?env.sh must set ROMAN_PHOT_OUTPUT_ROOT}"
RUN_ROOT="${RUN_ROOT:-$ROMAN_PHOT_OUTPUT_ROOT/_runs}"
CHUNK="${CHUNK:-8}"
THROTTLE="${THROTTLE:-20}"
mkdir -p "$RUN_ROOT"

exec 9>"$RUN_ROOT/.submit.lock"
if ! flock -n 9; then
    echo "submit.sh: another cycle is planning; exiting" >&2
    exit 0
fi

# Pull --epsf-lib-add DIR out of our args and forward it to roman-phot (after --),
# anchoring relative DIRs at ROMAN_PHOT_OUTPUT_ROOT so the library lands there.
PLAN_ARGS=()
PHOT_EXTRA=()
SEEN_DOUBLE_DASH=0
while [[ $# -gt 0 ]]; do
    if [[ $SEEN_DOUBLE_DASH -eq 0 && "$1" == "--epsf-lib-add" ]]; then
        [[ $# -ge 2 ]] || { echo "submit.sh: --epsf-lib-add needs a DIR" >&2; exit 2; }
        DIR="$2"; shift 2
        [[ "$DIR" = /* ]] || DIR="$ROMAN_PHOT_OUTPUT_ROOT/$DIR"
        mkdir -p "$DIR"
        PHOT_EXTRA+=(--epsf-lib-add "$DIR")
    else
        [[ "$1" == "--" ]] && SEEN_DOUBLE_DASH=1
        PLAN_ARGS+=("$1"); shift
    fi
done
if [[ ${#PHOT_EXTRA[@]} -gt 0 ]]; then
    if [[ $SEEN_DOUBLE_DASH -eq 0 ]]; then PLAN_ARGS+=(--); fi
    PLAN_ARGS+=("${PHOT_EXTRA[@]}")
fi

RUN_DIR="$RUN_ROOT/$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$RUN_DIR/logs"
MANIFEST="$RUN_DIR/manifest.jsonl"

N_TASKS=$(roman-phot-batch plan --manifest "$MANIFEST" --chunk "$CHUNK" \
          --output-root "$ROMAN_PHOT_OUTPUT_ROOT" --runs-root "$RUN_ROOT" "${PLAN_ARGS[@]}" | tail -n 1)
if [[ "$N_TASKS" == "0" ]]; then
    echo "submit.sh: nothing to do"
    rm -rf "$RUN_DIR"
    exit 0
fi

PART=${PARTITION:+--partition=$PARTITION}
ARRAY_ID=$(sbatch --parsable $PART \
    --array="0-$((N_TASKS - 1))%${THROTTLE}" \
    --output="$RUN_DIR/logs/%x-%A_%a.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/phot_array.sbatch")
REPORT_ID=$(sbatch --parsable $PART \
    --dependency="afterany:${ARRAY_ID}" \
    --output="$RUN_DIR/logs/%x-%j.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/phot_report.sbatch")
echo "submit.sh: $N_TASKS task(s) -> array $ARRAY_ID, report $REPORT_ID, run dir $RUN_DIR"
