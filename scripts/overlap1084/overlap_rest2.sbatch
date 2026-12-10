#!/bin/bash
#SBATCH --job-name=overlap1084b
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/_runs/overlap1084b_%j.out
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
python scripts/overlap1084/euclid_ned2.py
