#!/bin/bash
#SBATCH --job-name=vega-extract
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=2:00:00
#SBATCH --array=0-17
#SBATCH --output=_runs/vega1085/extract_%A_%a.out
cd /home/mrizzo/roman-mast-tools
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating
python scripts/vega1085/extract.py $O/cache $O $SLURM_ARRAY_TASK_ID 18
