#!/bin/bash
#SBATCH --job-name=zoom1083-test
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; cd /home/mrizzo/roman-mast-tools
python scripts/fig1083/native_rgb.py g4 --ntasks 16 --bin 4 --unsharp 22 1.0
python scripts/fig1083/native_rgb.py test --bin 4 --unsharp 22 1.0 --cache notes/figures/snapshot1083/zoom_unsharp_test.png
