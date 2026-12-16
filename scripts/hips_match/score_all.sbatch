#!/bin/bash
#SBATCH --job-name=skyscore
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=28G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/skytest/score_%j.out
cd /home/mrizzo/roman-mast-tools
B=s3-nexus/scratch2/mosaics/skytest_f146
for v in match keep ovl_plane ovl_quad ovl_plane_nodestripe; do
  f=$B/$v/filter_F146_n18/filter_F146_n18_bin1.fits
  [ -f $f ] && python scripts/hips_match/score_variant.py $f $v notes/figures/hips_match/skytest/score_$v.json &
done; wait
