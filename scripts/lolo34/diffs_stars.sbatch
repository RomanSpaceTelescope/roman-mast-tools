#!/bin/bash
#SBATCH --job-name=diffs-stars
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/l1_p27_diffs/logs/stars_%A_%a.out
# extract: sbatch --array=1-18 diffs_stars.sbatch extract INV DIFFS_ROOT OUTDIR   (task id = SCA)
# plot:    sbatch diffs_stars.sbatch plot OUTDIR FIGDIR
set -eo pipefail
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
if [[ $1 == extract ]]; then
  /home/mrizzo/.conda/envs/roman-mast-tools/bin/python scripts/lolo34/diffs_stars.py extract "$2" "$3" "$SLURM_ARRAY_TASK_ID" "$4"
else
  /home/mrizzo/.conda/envs/roman-mast-tools/bin/python scripts/lolo34/diffs_stars.py plot "$2" "$3"
fi
