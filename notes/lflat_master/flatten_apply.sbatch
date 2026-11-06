#!/bin/bash
#SBATCH --job-name=flatten-1061
#SBATCH --partition=hpc-big-mem-st
#SBATCH --mem=48G
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
source ~/env.sh; eval "$(conda shell.bash hook)"; conda activate roman-mast-tools
cd /efs/roman_shared/mrizzo/roman-mast-tools
M=/mnt/roman-science-east-2/mrizzo/scratch3/mosaics; FIT=$M/flatten_test/overlapgain_sca_lflat; OUT=$M/overlapgain_sca_lflat_flat
set -e
for f in F062_n36 F106_n18 F146_n18 F158_n18 F213_n18; do
  python notes/lflat_master/flatten_apply.py $M/overlapgain_sca_lflat/filter_$f ${f%_*} $FIT $OUT &
done; wait
for f in F062_n36 F106_n18 F146_n18 F158_n18 F213_n18; do roman-hips $OUT/filter_$f --workers 8; done
roman-hips --rgb $OUT/filter_F062_n36 $OUT/filter_F158_n18 $OUT/filter_F213_n18 --out-dir $OUT/rgb_F062_F158_F213_hips --workers 8
