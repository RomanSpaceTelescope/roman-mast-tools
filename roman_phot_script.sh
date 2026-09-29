#!/bin/bash
#SBATCH --job-name=roman-phot
#SBATCH --output=roman-phot_%j.txt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --time=12:00:00
#SBATCH --partition=cpun-2xlg
#SBATCH --error=roman-phot_error_%j.txt

roman-phot "$@"
