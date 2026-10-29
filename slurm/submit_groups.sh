#!/bin/bash
# Run roman-fits --stack or roman-mosaic with one SLURM array task per
# --group-by group: plan (lists the groups, on this node) -> array -> report.
#
# Usage:
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh roman-mosaic <args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh roman-fits --stack <args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh --split N roman-mosaic <args...>
#   ROMAN_PHOT_ENV=/shared/roman/env.sh slurm/submit_groups.sh --retry RUN_DIR
# Examples:
#   slurm/submit_groups.sh roman-mosaic --program 1084 --filter F158
#   slurm/submit_groups.sh --split 4 roman-mosaic --program 1084 --filter F158
#   slurm/submit_groups.sh roman-fits --stack --group-by dither --program 1031 --pass 3
#   slurm/submit_groups.sh --retry $ROMAN_PHOT_OUTPUT_ROOT/_runs/groups-20261004T120000Z
#
# The arguments are the tool's own; check the groups first with the tool's
# --list. --retry reruns the tasks a finished run's report listed in
# retry.txt (failed, or killed before finishing), with the same manifest.
#
# --split N (roman-mosaic only) also splits each group: a 'ref' array (one
# task per group: grid + first exposure), a 'part' array (N exposures per
# task, all groups) once the refs are done, and a 'merge' array (one task
# per group: adds the parts, writes the mosaic) once the parts are done.
#
# Knobs (env): THROTTLE max concurrent tasks (default 6; each task keeps 3
# MAST downloads going), CPUS / MEM / TIME per task (default 4 / 16G /
# 08:00:00, see group_array.sbatch), PARTITION, RUN_ROOT (default
# $ROMAN_PHOT_OUTPUT_ROOT/_runs, else ./_runs), AFTER (job id the first array
# waits for, afterany).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${ROMAN_PHOT_ENV:?set ROMAN_PHOT_ENV to your env.sh (see env.sh.example)}"
source "$ROMAN_PHOT_ENV"
THROTTLE="${THROTTLE:-6}"

if [[ $# -lt 1 ]]; then
    echo "usage: $0 [--split N] roman-mosaic|roman-fits <args...>  |  $0 --retry RUN_DIR" >&2
    exit 2
fi

# Task indices per stage ('' = whole groups; ref/part/merge = split run).
declare -A ARRAYS=()
if [[ "$1" == "--retry" ]]; then
    RUN_DIR="$(cd "${2:?--retry needs the run directory}" && pwd)"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    for f in retry retry_ref retry_part retry_merge; do
        if [[ -s "$RUN_DIR/$f.txt" ]]; then
            stage="${f#retry}"; stage="${stage#_}"
            ARRAYS[${stage:-group}]="$(tr -d '[:space:]' < "$RUN_DIR/$f.txt")"
        fi
    done
    if [[ ${#ARRAYS[@]} -eq 0 ]]; then
        echo "submit_groups.sh: no retry*.txt in $RUN_DIR (nothing to rerun, or the report hasn't run)" >&2
        exit 1
    fi
    rm -f "$RUN_DIR/report.done"
else
    PLAN_OPTS=()
    if [[ "$1" == "--split" ]]; then
        PLAN_OPTS=(--split "${2:?--split needs N, the exposures per part task}")
        shift 2
    fi
    RUN_ROOT="${RUN_ROOT:-${ROMAN_PHOT_OUTPUT_ROOT:-$PWD}/_runs}"
    RUN_DIR="$RUN_ROOT/groups-$(date -u +%Y%m%dT%H%M%SZ)"
    mkdir -p "$RUN_DIR/logs"
    MANIFEST="$RUN_DIR/manifest.jsonl"
    PLAN_OUT=$(roman-group-batch plan --manifest "$MANIFEST" \
        ${PLAN_OPTS[@]+"${PLAN_OPTS[@]}"} "$@" | tail -n 1)
    read -r N_TASKS N_PARTS <<< "$PLAN_OUT"
    if [[ "${N_TASKS:-0}" == "0" ]]; then
        echo "submit_groups.sh: no groups match; nothing to do"
        rm -rf "$RUN_DIR"
        exit 0
    fi
    if [[ ${#PLAN_OPTS[@]} -eq 0 ]]; then
        ARRAYS[group]="0-$((N_TASKS - 1))"
    else
        ARRAYS[ref]="0-$((N_TASKS - 1))"
        [[ "$N_PARTS" -gt 0 ]] && ARRAYS[part]="0-$((N_PARTS - 1))"
        ARRAYS[merge]="0-$((N_TASKS - 1))"
    fi
fi

OPTS=()
[[ -n "${PARTITION:-}" ]] && OPTS+=(--partition="$PARTITION")
TASK_OPTS=()
[[ -n "${CPUS:-}" ]] && TASK_OPTS+=(--cpus-per-task="$CPUS")
[[ -n "${MEM:-}" ]] && TASK_OPTS+=(--mem="$MEM")
[[ -n "${TIME:-}" ]] && TASK_OPTS+=(--time="$TIME")

# Stages run in order: each array starts once the previous one has ended.
DEP="${AFTER:-}"  # AFTER=JOBID: first array waits for that job (afterany)
SUMMARY=()
for stage in group ref part merge; do
    [[ -n "${ARRAYS[$stage]:-}" ]] || continue
    DEP_OPT=()
    [[ -n "$DEP" ]] && DEP_OPT=(--dependency="afterany:${DEP}")
    NAME=roman-groups
    [[ "$stage" != group ]] && NAME="roman-groups-$stage"
    DEP=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} ${TASK_OPTS[@]+"${TASK_OPTS[@]}"} \
        ${DEP_OPT[@]+"${DEP_OPT[@]}"} --job-name="$NAME" \
        --array="${ARRAYS[$stage]}%${THROTTLE}" \
        --output="$RUN_DIR/logs/%x-%A_%a.out" \
        --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV",STAGE="${stage#group}" \
        "$HERE/group_array.sbatch")
    SUMMARY+=("$stage ${ARRAYS[$stage]} -> array $DEP")
done
REPORT_ID=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} \
    --dependency="afterany:${DEP}" \
    --output="$RUN_DIR/logs/%x-%j.out" \
    --export=ALL,MANIFEST="$MANIFEST",ROMAN_PHOT_ENV="$ROMAN_PHOT_ENV" \
    "$HERE/group_report.sbatch")
echo "submit_groups.sh: $(IFS=';'; echo "${SUMMARY[*]}"); report $REPORT_ID, run dir $RUN_DIR"
