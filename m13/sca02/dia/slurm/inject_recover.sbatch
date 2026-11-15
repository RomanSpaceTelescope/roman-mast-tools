#!/bin/bash
#SBATCH --job-name=dia-injrec
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=120G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/slurm/dia-injrec-%j.out
set -euo pipefail
source ~/env.sh
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02 && /home/mrizzo/.conda/envs/roman-mast-tools/bin/python dia_inject_recover.py dia/inject_test.csv dia_inj/lc dia_test_grad/lc
