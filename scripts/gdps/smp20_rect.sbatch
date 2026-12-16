#!/bin/bash
#SBATCH --job-name=smp20rect
#SBATCH --partition=cpun-2xlg
#SBATCH --array=1-18
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=_scratch/smp20/rect_%a.log
# one rectified order-1 cutout per SCA: scripts/gdps/smp20_rect.py on the selected exposure (list: _scratch/smp20/dl_list.txt)
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
read v n s < <(sed -n "${SLURM_ARRAY_TASK_ID}p" _scratch/smp20/dl_list.txt); n4=$(printf %04d $n); s2=$(printf %02d $s)
python -I scripts/gdps/smp20_rect.py $R/01014/l2/r${v}_${n4}_wfi${s2}_grism_cal.asdf 14.022449 -70.3238144 _scratch/smp20/rect_sca${s2}.npz 40
