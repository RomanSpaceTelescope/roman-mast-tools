#!/bin/bash
#SBATCH --job-name=m13-pages-all
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var/cand_pages-%j.out
source ~/env.sh
cd /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/var
/home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I cand_pages.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/phot/lc_r2.5_decontam figs_decontam && M13_DITHER=0 /home/mrizzo/.conda/envs/roman-mast-tools/bin/python -I cand_pages.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02/dia/lc figs_dia
