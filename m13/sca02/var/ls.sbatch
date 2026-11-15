#!/bin/bash
#SBATCH --job-name=m13-ls
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --array=0-15
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var/ls-%A_%a.out
source ~/env.sh
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var/ls.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02 16
