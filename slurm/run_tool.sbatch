#!/bin/bash
# Manual single-job runner for roman-mosaic / roman-color / roman-fits / roman-phot /
# roman-flat / roman-hips (and roman-lolo, also as an array: one task per (set, SCA) with
# --slurm-array; roman-catalog-force, an array over SCA files with --slurm-array,
# then --merge).
#
# roman-psf-grating: one job with --workers threads, or an array with --slurm-array
# (one task per SCA file; N = `roman-psf-grating <args> --count`, which also saves the
# file list the tasks read, so run it first), then --merge.
# roman-flat has no --slurm-array of its own: it parallelizes SCA-file downloads
# with --workers threads inside one job. Match --workers to --cpus-per-task.
#
# Usage:
#   sbatch slurm/run_tool.sbatch roman-phot    <args...>
#   sbatch slurm/run_tool.sbatch --partition=PART roman-phot <args...>
#   sbatch --array=0-N slurm/run_tool.sbatch roman-lolo run <args...> --slurm-array
#   sbatch slurm/run_tool.sbatch roman-mosaic  <args...>
#   sbatch slurm/run_tool.sbatch roman-color   <args...>
#   sbatch slurm/run_tool.sbatch roman-fits    <args...>
#   sbatch slurm/run_tool.sbatch roman-flat    <args...>
#   sbatch slurm/run_tool.sbatch roman-psf-grating <args...>
#   sbatch --array=0-N slurm/run_tool.sbatch roman-psf-grating <args...> --slurm-array
#   sbatch --dependency=afterany:JOB slurm/run_tool.sbatch roman-psf-grating <same args> --merge
#   sbatch slurm/run_tool.sbatch roman-hips    MOSAIC_DIR [args...]
#   sbatch slurm/run_tool.sbatch roman-catalog PROGRAM_DIR [args...]
#   sbatch --array=0-N slurm/run_tool.sbatch roman-catalog-force PROGRAM_DIR --slurm-array
#   sbatch --dependency=afterany:JOB slurm/run_tool.sbatch roman-catalog-force PROGRAM_DIR --merge
#
# roman-stars on a big root: `roman-stars ROOT --count` -> N tasks; array
#   sbatch --array=0-N slurm/run_tool.sbatch roman-stars ROOT --slurm-array
# reads the exposures into ROOT/analysis/stars/cache/parts; then one job with
# --workers = --cpus-per-task (and enough --mem for the matching) does the rest:
#   sbatch --dependency=afterany:JOB --mem=100G --cpus-per-task=16 slurm/run_tool.sbatch roman-stars ROOT --workers 16
#
# roman-cog (per-exposure aperture corrections): `roman-cog PROG --count` -> N; then
#   sbatch --array=0-N slurm/run_tool.sbatch roman-cog PROG --slurm-array ; then --merge
#
# Same resource settings as phot_array.sbatch (18 CPUs, 60G, 4h).
#SBATCH --job-name=roman-tool
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=04:00:00
#SBATCH --requeue
# Logs go to slurm/_runs/sbatch/ relative to the directory you run sbatch from (repo root); the folder must exist first
#SBATCH --output=slurm/_runs/sbatch/slurm-%j.out
set -euo pipefail
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

if [[ $# -lt 1 ]]; then
    echo "usage: sbatch $0 [--partition=PART] <roman-phot|roman-mosaic|roman-color|roman-fits|roman-flat|roman-hips|roman-lolo|roman-catalog|roman-catalog-force|roman-psf-grating|roman-stars|roman-zoom> [args...]" >&2
    exit 2
fi

PARTITION=""
if [[ "$1" == --partition=* ]]; then
    PARTITION="${1#--partition=}"
    shift
fi

TOOL="$1"
shift

case "$TOOL" in
    roman-phot|roman-mosaic|roman-color|roman-fits|roman-flat|roman-hips|roman-lolo|roman-catalog|roman-catalog-force|roman-psf-grating|roman-stars|roman-nea|roman-trend|roman-cog|roman-lflat|roman-background|roman-zoom|roman-ssc-spec-compare) ;;
    *) echo "unsupported tool: $TOOL" >&2; exit 2 ;;
esac

echo "[$(date -u +%FT%TZ)] job ${SLURM_JOB_ID} on $(hostname): ${SLURM_CPUS_PER_TASK} CPUs"
echo "[$(date -u +%FT%TZ)] running: $TOOL $*"

if [[ -n "$PARTITION" ]]; then
    # one task: with --exclusive (or --ntasks unset on a big node) srun would start
    # one copy per --cpus-per-task block, all writing the same outputs (2026-12-06)
    exec srun --partition="$PARTITION" --ntasks=1 --cpus-per-task="${SLURM_CPUS_PER_TASK:-1}" "$TOOL" "$@"
else
    exec "$TOOL" "$@"
fi
