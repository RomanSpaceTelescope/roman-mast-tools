#!/bin/bash
# Run roman-fits --stack or roman-mosaic with one SLURM array task per
# --group-by group: plan (lists the groups, on this node) -> array -> report.
#
# Usage:
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh roman-mosaic <args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh roman-fits --stack <args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh --retry RUN_DIR
# Examples:
#   slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158
#   slurm/submit_groups.sh roman-fits --stack --group-by dither --program 1031 --pass 3
#   slurm/submit_groups.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-20261004T120000Z
#
# The arguments are the tool's own; check the groups first with the tool's
# --list. --retry reruns the tasks a finished run's report listed in
# retry.txt (failed, or killed before finishing), with the same manifest.
#
# Knobs (env): THROTTLE max concurrent tasks (default 6; each task keeps 3
# MAST downloads going), CPUS / MEM / TIME per task (default 4 / 16G /
# 08:00:00, see group_array.sbatch), PARTITION, RUN_ROOT (default
# $ROMAN_PHOT_OUTPUT_ROOT/_runs, else ./_runs).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
THROTTLE="${THROTTLE:-6}"

if [[ $# -lt 1 ]]; then
    echo "usage: $0 roman-mosaic|roman-fits <args...>  |  $0 --retry RUN_DIR" >&2
    exit 2
fi

if [[ "$1" == "--retry" ]]; then
    RUN_DIR="$(cd "${2:?--retry needs the run directory}" && pwd)"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    if [[ ! -s "$RUN_DIR/retry.txt" ]]; then
        echo "submit_groups.sh: no retry.txt in $RUN_DIR (nothing to rerun, or the report hasn't run)" >&2
        exit 1
    fi
    ARRAY="$(tr -d '[:space:]' < "$RUN_DIR/retry.txt")"
    rm -f "$RUN_DIR/report.done"
else
    RUN_ROOT="${RUN_ROOT:-${ROMAN_PHOT_OUTPUT_ROOT:-$PWD}/_runs}"
    RUN_DIR="$RUN_ROOT/groups-$(date -u +%Y%m%dT%H%M%SZ)"
    mkdir -p "$RUN_DIR/logs"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    N_TASKS=$(roman-group-batch plan --manifest "$MANIFEST" "$@" | tail -n 1)
    if [[ "$N_TASKS" == "0" ]]; then
        echo "submit_groups.sh: no groups match; nothing to do"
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
    "$HERE/group_array.sbatch")
REPORT_ID=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} \
    --dependency="afterany:${ARRAY_ID}" \
    --output="$RUN_DIR/logs/%x-%j.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/group_report.sbatch")
echo "submit_groups.sh: tasks $ARRAY -> array $ARRAY_ID, report $REPORT_ID, run dir $RUN_DIR"
