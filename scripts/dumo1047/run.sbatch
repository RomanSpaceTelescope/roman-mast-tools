#!/bin/bash
#SBATCH --job-name=datadumo1047
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=scripts/dumo1047/%x-%j.out
set -euo pipefail
source ~/env.sh
IN=/home/mrizzo/roman-mast-tools/s3-nexus/01047/l2/r0104701001001007001_0002_wfi12_f158_cal.asdf
OUT=/home/mrizzo/roman-mast-tools/s3-nexus/01047/l2/r0104701001001007001_0002_wfi12_f158_datadumo_cal.asdf
python -I /home/mrizzo/roman-mast-tools/scripts/dumo1047/make_data_plus_dumo.py "$IN" "$OUT"
