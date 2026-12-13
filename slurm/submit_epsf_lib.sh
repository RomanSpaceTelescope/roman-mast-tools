#!/bin/bash
# Build an ePSF library (roman-epsf-lib build) with one SLURM array task per
# (filter, SCA): plan (lists the pairs with star files, on this node) ->
# array -> report (LIB/report/, as a single build writes it).
#
# Usage:
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_epsf_lib.sh LIB [build options...]
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_epsf_lib.sh --retry RUN_DIR
# Examples:
#   slurm/submit_epsf_lib.sh /shared/roman/epsf_lib
#   slurm/submit_epsf_lib.sh /shared/roman/epsf_lib --filters F158 F213 --programs 1043 1084
#   slurm/submit_epsf_lib.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/epsf-lib-20261006T120000Z
#
# The options are roman-epsf-lib build's (--filters, --scas, --programs,
# --exclude, --since, --until, --max-stars, --min-stars, --oversampling).
# --retry reruns the tasks a finished run's report listed in retry.txt
# (failed, or killed before finishing), then writes the report again.
#
# Knobs (env): CHUNK (filter, SCA) pairs per task (default 1; each takes
# ~0.5-1 min), THROTTLE max concurrent tasks (default 64; no MAST traffic,
# only reads of LIB/stars), CPUS / MEM / TIME per task (default 1 / 8G /
# 01:00:00, see epsf_lib_array.sbatch), PARTITION, RUN_ROOT (default
# $ROMAN_PHOT_OUTPUT_ROOT/_runs, else ./_runs).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
THROTTLE="${THROTTLE:-64}"
CHUNK="${CHUNK:-1}"

if [[ $# -lt 1 ]]; then
    echo "usage: $0 LIB [roman-epsf-lib build options...]  |  $0 --retry RUN_DIR" >&2
    exit 2
fi

if [[ "$1" == "--retry" ]]; then
    RUN_DIR="$(cd "${2:?--retry needs the run directory}" && pwd)"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    if [[ ! -s "$RUN_DIR/retry.txt" ]]; then
        echo "submit_epsf_lib.sh: no retry.txt in $RUN_DIR (nothing to rerun, or the report hasn't run)" >&2
        exit 1
    fi
    ARRAY="$(tr -d '[:space:]' < "$RUN_DIR/retry.txt")"
    rm -f "$RUN_DIR/report.done"
else
    RUN_ROOT="${RUN_ROOT:-${ROMAN_PHOT_OUTPUT_ROOT:-$PWD}/_runs}"
    RUN_DIR="$RUN_ROOT/epsf-lib-$(date -u +%Y%m%dT%H%M%SZ)"
    mkdir -p "$RUN_DIR/logs"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    N_TASKS=$(roman-epsf-lib-batch plan --manifest "$MANIFEST" --chunk "$CHUNK" "$@" | tail -n 1)
    if [[ "$N_TASKS" == "0" ]]; then
        echo "submit_epsf_lib.sh: no star files match; nothing to build (roman-phot --epsf-lib-add first)"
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
    "$HERE/epsf_lib_array.sbatch")
REPORT_ID=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} \
    --dependency="afterany:${ARRAY_ID}" \
    --output="$RUN_DIR/logs/%x-%j.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/epsf_lib_report.sbatch")
echo "submit_epsf_lib.sh: tasks $ARRAY -> array $ARRAY_ID, report $REPORT_ID, run dir $RUN_DIR"
