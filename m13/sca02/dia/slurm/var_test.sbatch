#!/bin/bash
#SBATCH --job-name=dia-var
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/slurm/dia-var-%A_%a.out
set -euo pipefail
source ~/env.sh
export OMP_NUM_THREADS=2 M13_LCDIR=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia_test_grad/lc M13_DITHER=0 M13_ISO=0
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia_test_grad/var && /home/mrizzo/.conda/envs/roman-mast-tools/bin/python /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var/var.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02 /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia_test_grad/lc /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia_test_grad/var
