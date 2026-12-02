#!/bin/bash
#SBATCH --job-name=cov1084g
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/cov1084/greedy-%j.out
cd /home/mrizzo/roman-mast-tools
python scripts/cov1084/coverage.py "$@"
