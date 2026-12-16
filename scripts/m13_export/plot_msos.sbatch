#!/bin/bash
#SBATCH --job-name=m13-msos
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=2
#SBATCH --mem=100G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc/slurm/msos-%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I scripts/m13_export/plot_msos.py notes/figures/m13_export/msos_v2_sca02_candidates_radec.csv notes/figures/m13_export/msos
