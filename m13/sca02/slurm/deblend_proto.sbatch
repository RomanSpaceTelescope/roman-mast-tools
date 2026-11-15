#!/bin/bash
#SBATCH --job-name=m13-deblend-proto
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/deblend_proto-%j.out
source ~/env.sh
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02
for B in 2050,2300,2300,2550 1650,1900,2150,2400; do M13_BOX=$B /home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I deblend.py; done
