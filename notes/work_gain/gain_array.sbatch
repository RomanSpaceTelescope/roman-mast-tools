#!/bin/bash
#SBATCH -p mem-int,mem-med
#SBATCH -c 2
#SBATCH --mem=28G
#SBATCH -t 4:00:00
#SBATCH -J gain1027
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/analysis/gain/logs/gain-%A_%a.out
source ~/env.sh
export MAST_API_TOKEN="$(cat /home/mrizzo/roman-mast-tools/mast_api_token.txt)"
cd /home/mrizzo/roman-mast-tools
~/.conda/envs/roman-mast-tools/bin/python -I notes/work_gain/gain_sca.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01027/analysis/gain $SLURM_ARRAY_TASK_ID
