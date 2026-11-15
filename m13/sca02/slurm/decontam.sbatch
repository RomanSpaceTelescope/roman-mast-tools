#!/bin/bash
#SBATCH --job-name=m13-decontam
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/slurm/decontam-%j.out
source ~/env.sh
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/decontam.py
