#!/bin/bash
#SBATCH -p mem-int,mem-med
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -t 2:00:00
#SBATCH -J flatgain -a 0-6
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/analysis/gain/flat_check/flat_vs_gain-%A_%a.out
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
F=(F062 F087 F106 F129 F146 F184 F213); F=${F[$SLURM_ARRAY_TASK_ID]}
~/.conda/envs/roman-mast-tools/bin/python -I notes/work_gain/flat_vs_gain.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/analysis/gain/flat_check/flat_vs_gain_$F.csv $F
