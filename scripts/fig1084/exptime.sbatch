#!/bin/bash
#SBATCH --job-name=fig1084exp
#SBATCH --time=02:00:00
#SBATCH --mem=28G
#SBATCH --partition=mem-int
#SBATCH --cpus-per-task=2
#SBATCH --output=scripts/fig1084/exptime-%j.out
cd /home/mrizzo/roman-mast-tools
python scripts/fig1084/patch_exptime.py
