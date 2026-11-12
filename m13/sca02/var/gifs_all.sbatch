#!/bin/bash
#SBATCH --job-name=m13-gifs-all
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var/gifs-%j.out
source ~/env.sh
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I gifs.py cut && /home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I gifs.py render /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/phot/lc_r2.5_decontam && /home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I gifs.py render /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/lc
