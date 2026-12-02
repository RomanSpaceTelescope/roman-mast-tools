#!/bin/bash
#SBATCH --job-name=lolo-persist
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo-persist-%j.out
# usage: sbatch scripts/lolo34/alpha_per_star.sbatch <args of panel_c_persistence.py>
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/panel_c_persistence.py "$@"
