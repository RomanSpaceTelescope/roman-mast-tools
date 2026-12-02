#!/bin/bash
#SBATCH --job-name=lolo-fields
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/lolo_fields/%j.out
# sbatch scripts/lolo34/field_diversity.sbatch ROOT OUT.csv FIGDIR
set -eo pipefail
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
$PY scripts/lolo34/field_diversity.py score "$1" "$2" 4
$PY scripts/lolo34/field_diversity.py plot "$2" "$3"
