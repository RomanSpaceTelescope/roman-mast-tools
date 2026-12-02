#!/bin/bash
#SBATCH --job-name=fig1084bin
#SBATCH --time=02:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/fig1084/bin-%j.out
cd /home/mrizzo/roman-mast-tools
python scripts/fig1084/f158_mosaic_figure.py bin --block 8 --cache s3-nexus/01084/mosaics_selfcal/filter_F158_n185/F158_figure_bin8.npz
