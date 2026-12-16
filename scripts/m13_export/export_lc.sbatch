#!/bin/bash
# sbatch --array=0-2 scripts/m13_export/export_lc.sbatch          (one version per task)
# sbatch --dependency=afterok:<id> scripts/m13_export/export_lc.sbatch xmatch
# fainter stars: add --fmin 50 to both (files get a _fmin50 suffix)
#SBATCH --job-name=m13-export
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --time=03:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc/slurm/export-%A_%a.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
VERS=(ep1_v2A ep1_v2B ep2_v3B)
# first arg = version or xmatch; if it is missing or an option (--fmin N), use the array task's version
if [[ $# -gt 0 && $1 != --* ]]; then ARG=$1; shift; else ARG=${VERS[${SLURM_ARRAY_TASK_ID:-0}]}; fi
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I scripts/m13_export/export_lc.py "$ARG" "$@"
