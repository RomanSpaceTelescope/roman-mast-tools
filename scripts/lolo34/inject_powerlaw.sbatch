#!/bin/bash
#SBATCH --job-name=lolo-inj
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/lolo-inj-%j.out
# usage: sbatch scripts/lolo34/alpha_per_star.sbatch <args of inject_powerlaw.py>
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || source activate roman-mast-tools
cd /home/mrizzo/roman-mast-tools
python -W ignore scripts/lolo34/inject_powerlaw.py "$@"
