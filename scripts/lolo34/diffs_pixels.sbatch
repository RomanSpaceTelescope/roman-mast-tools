#!/bin/bash
#SBATCH --job-name=diffs-pix
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/l1_p27_diffs/logs/pix_%A_%a.out
# extract: sbatch --array=1-18 diffs_pixels.sbatch extract INV DIFFS_ROOT STARS_DIR OUTDIR   (task id = SCA)
# plot:    sbatch diffs_pixels.sbatch plot OUTDIR STARS_DIR FIGDIR
set -eo pipefail
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
if [[ $1 == extract ]]; then $PY scripts/lolo34/diffs_pixels.py extract "$2" "$3" "$4" "$SLURM_ARRAY_TASK_ID" "$5"
else $PY scripts/lolo34/diffs_pixels.py plot "$2" "$3" "$4"; fi
