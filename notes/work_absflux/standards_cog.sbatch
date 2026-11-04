#!/bin/bash
#SBATCH -p mem-int,mem-med
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 2:00:00
#SBATCH -J stdcog
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/cog/logs/cog-%A_%a.out
source ~/env.sh
export MAST_API_TOKEN="$(cat /home/mrizzo/roman-mast-tools/mast_api_token.txt)"
cd /home/mrizzo/roman-mast-tools
~/.conda/envs/roman-mast-tools/bin/python -I notes/work_absflux/standards_cog.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/standards_detections.csv /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/analysis/absflux/cog --ntask 200
