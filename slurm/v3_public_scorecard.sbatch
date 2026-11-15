#!/bin/bash
#SBATCH --job-name=pubscore
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/pubscore_%j.out
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
T=s3-nexus/01043/analysis/ice_public/trends/R1_v3boszqe_noS0_p7_aper_dumo_cog10_auto
python -I notebooks/ice_public/public_scorecard.py \
  --changes s3-nexus/01043/analysis/ice_public/money/v3boszqe_noS0_p7_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet \
  --segments $T/01043_aper_dumo_segments.csv --repeat-mag $T/01043_aper_dumo_repeat_mag.csv \
  --catalog s3-nexus/01043/catalog_ice/01043_catalog.csv --model-last-utc 2026-10-29T15:03:00 \
  --label v3 --out-dir s3-nexus/01043/analysis/ice_public/money/v3_public_scorecard
