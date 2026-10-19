#!/bin/bash
# Manual single-job runner for roman-mosaic / roman-color / roman-fits / roman-phot /
# roman-flat / roman-hips (and roman-lolo, also as an array: one task per (set, SCA) with
# --slurm-array; roman-catalog-force, an array over SCA files with --slurm-array,
# then --merge; roman-dia diff/forced, an array over pointing groups with --slurm-array).
#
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
#   sbatch slurm/run_tool.sbatch roman-hips    MOSAIC_DIR [args...]
#   sbatch slurm/run_tool.sbatch roman-catalog PROGRAM_DIR [args...]
#   sbatch --array=0-N slurm/run_tool.sbatch roman-catalog-force PROGRAM_DIR --slurm-array
#   sbatch --dependency=afterany:JOB slurm/run_tool.sbatch roman-catalog-force PROGRAM_DIR --merge
#   sbatch --array=0-N slurm/run_tool.sbatch roman-dia diff RUN --slurm-array   (N = groups - 1)
#   sbatch --dependency=afterok:JOB slurm/run_tool.sbatch roman-dia events RUN
#   sbatch --array=0-N slurm/run_tool.sbatch roman-dia forced RUN --slurm-array
#
# Same resource settings as phot_array.sbatch (18 CPUs, 60G, 4h).
#SBATCH --job-name=roman-tool
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=04:00:00
#SBATCH --requeue
set -euo pipefail
: "${ROMAN_PHOT_ENV:?ROMAN_PHOT_ENV must point at your env.sh}"
source "$ROMAN_PHOT_ENV"

if [[ $# -lt 1 ]]; then
    echo "usage: sbatch $0 [--partition=PART] <roman-phot|roman-mosaic|roman-color|roman-fits|roman-flat|roman-hips|roman-lolo|roman-catalog|roman-catalog-force|roman-dia> [args...]" >&2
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
    roman-phot|roman-mosaic|roman-color|roman-fits|roman-flat|roman-hips|roman-lolo|roman-catalog|roman-catalog-force|roman-dia) ;;
    *) echo "unsupported tool: $TOOL" >&2; exit 2 ;;
esac

echo "[$(date -u +%FT%TZ)] job ${SLURM_JOB_ID} on $(hostname): ${SLURM_CPUS_PER_TASK} CPUs"
echo "[$(date -u +%FT%TZ)] running: $TOOL $*"

if [[ -n "$PARTITION" ]]; then
    exec srun --partition="$PARTITION" "$TOOL" "$@"
else
    exec "$TOOL" "$@"
fi
