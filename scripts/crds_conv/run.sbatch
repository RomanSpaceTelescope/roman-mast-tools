#!/bin/bash
#SBATCH --job-name=crds_conv1043
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
cd ~/roman-mast-tools
source ~/env.sh
python scripts/crds_conv/compare_1043_conv.py "$OUT"
