#!/bin/bash
# Run romancal's L1 -> L2 exposure pipeline over a program's MAST L1 ramps,
# one SLURM array task per SCA file: plan (MAST query, on this node) ->
# array -> report.
#
# Usage:
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_l1.sh <plan args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_l1.sh --retry RUN_DIR
# Examples:
#   slurm/submit_l1.sh --program 1024                        # every L1 file without a MAST L2
#   slurm/submit_l1.sh --program 1024 --pass 27 --exposure-type WFI_IMAGE
#   slurm/submit_l1.sh --program 1024 --limit 1              # one SCA first, to size the job
#   slurm/submit_l1.sh --program 1024 --skip tweakreg        # skip pipeline steps
#   slurm/submit_l1.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/l1-20261005T120000Z
#
# The arguments are roman-l1-batch plan's (roman-l1-batch plan --help).
# Outputs: $ROMAN_PHOT_OUTPUT_ROOT/<program>/l2/<exp_label>/*_cal.asdf etc.
# SCA files already done are skipped, so submitting again is safe.
#
# Knobs (env): THROTTLE max concurrent tasks (default 18; each downloads a
# ~0.5 GB ramp, then calibrates it), CHUNK SCA files per task (default 1),
# CPUS / MEM / TIME per task (default 2 / 32G / 02:00:00, see
# l1_array.sbatch), PARTITION, RUN_ROOT (default
# $ROMAN_PHOT_OUTPUT_ROOT/_runs).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
: "${ROMAN_PHOT_OUTPUT_ROOT:?env.sh must set ROMAN_PHOT_OUTPUT_ROOT}"
THROTTLE="${THROTTLE:-18}"
CHUNK="${CHUNK:-1}"

if [[ $# -lt 1 ]]; then
    echo "usage: $0 <roman-l1-batch plan args...>  |  $0 --retry RUN_DIR" >&2
    exit 2
fi

if [[ "$1" == "--retry" ]]; then
    RUN_DIR="$(cd "${2:?--retry needs the run directory}" && pwd)"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    if [[ ! -s "$RUN_DIR/retry.txt" ]]; then
        echo "submit_l1.sh: no retry.txt in $RUN_DIR (nothing to rerun, or the report hasn't run)" >&2
        exit 1
    fi
    ARRAY="$(tr -d '[:space:]' < "$RUN_DIR/retry.txt")"
    rm -f "$RUN_DIR/report.done"
else
    RUN_ROOT="${RUN_ROOT:-$ROMAN_PHOT_OUTPUT_ROOT/_runs}"
    RUN_DIR="$RUN_ROOT/l1-$(date -u +%Y%m%dT%H%M%SZ)"
    mkdir -p "$RUN_DIR/logs"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    N_TASKS=$(roman-l1-batch plan --manifest "$MANIFEST" --chunk "$CHUNK" \
              --output-root "$ROMAN_PHOT_OUTPUT_ROOT" "$@" | tail -n 1)
    if [[ "$N_TASKS" == "0" ]]; then
        echo "submit_l1.sh: nothing to do"
        rm -rf "$RUN_DIR"
        exit 0
    fi
    ARRAY="0-$((N_TASKS - 1))"
fi

OPTS=()
[[ -n "${PARTITION:-}" ]] && OPTS+=(--partition="$PARTITION")
TASK_OPTS=()
[[ -n "${CPUS:-}" ]] && TASK_OPTS+=(--cpus-per-task="$CPUS")
[[ -n "${MEM:-}" ]] && TASK_OPTS+=(--mem="$MEM")
[[ -n "${TIME:-}" ]] && TASK_OPTS+=(--time="$TIME")

ARRAY_ID=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} ${TASK_OPTS[@]+"${TASK_OPTS[@]}"} \
    --array="${ARRAY}%${THROTTLE}" \
    --output="$RUN_DIR/logs/%x-%A_%a.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/l1_array.sbatch")
REPORT_ID=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} \
    --dependency="afterany:${ARRAY_ID}" \
    --output="$RUN_DIR/logs/%x-%j.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/l1_report.sbatch")
echo "submit_l1.sh: tasks $ARRAY -> array $ARRAY_ID, report $REPORT_ID, run dir $RUN_DIR"
