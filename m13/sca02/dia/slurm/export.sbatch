#!/bin/bash
#SBATCH --job-name=m13-export
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=120G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/slurm/export-%j.out
set -euo pipefail
source ~/env.sh
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python export_lc.py dia/lc m13_sca02_f146_dia --method "difference imaging (per-pointing leave-one-out reference) + fixed-position PSF fit"
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python export_lc.py phot/lc_r2.5_decontam m13_sca02_f146_aperture --method "aperture r 2.5 px on L2 data+dumo, variable neighbours removed" --dither-correct
