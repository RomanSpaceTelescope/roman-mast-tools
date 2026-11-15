#!/bin/bash
#SBATCH --job-name=convention
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/convention_%j.out
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
python -I notebooks/ice_public/plot_their_convention.py \
  --run v3 s3-nexus/01043/analysis/ice_public/money/v3boszqe_noS0_p7_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet \
  --run theirs_recipe s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/sca_epoch/star_changes_cog.parquet \
  --catalog s3-nexus/01043/catalog_ice/01043_catalog.csv --list car201_modulation_fit_stars.csv \
  --out-dir s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/their_convention
