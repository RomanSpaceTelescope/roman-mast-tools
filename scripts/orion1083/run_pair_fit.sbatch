#!/bin/bash
#SBATCH --job-name=orion-match
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/orion1083/%x_%j.out
source ~/env.sh; conda activate roman-mast-tools; cd /home/mrizzo/roman-mast-tools
O=notes/figures/orion1083; M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01083/mosaics_clean
FS=F062,F106,F146,F158,F213; C=83.8548,-5.4165
python scripts/orion1083/pair_bin8.py $O/pair_o9.npz 2 $M/snapshot_mosaic_color.json $M/snapshot_mosaic_color2.json
python scripts/hips_match/fit2.py $O/pair_o9.npz $O/fit.json --filters $FS --center $C
python scripts/hips_match/fit2.py $O/pair_o9.npz $O/fitsat.json --filters $FS --center $C --sat --init $O/fit.json
python scripts/hips_match/fit2.py $O/pair_o9.npz $O/fitsatbg.json --filters $FS --center $C --sat --bg --init $O/fit.json
