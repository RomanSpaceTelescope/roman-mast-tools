#!/bin/bash
#SBATCH --job-name=m13-ep1-finds
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc/slurm/ep1finds-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I scripts/m13_export/plot_ep1_finds.py notes/figures/m13_export/ep1_finds
